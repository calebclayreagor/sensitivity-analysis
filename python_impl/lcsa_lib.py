#!/usr/bin/env python
# coding: utf-8

import numpy as np
import roadrunner as RR
import pandas as pd
import seaborn as sbrn
import matplotlib, pyDOE
import matplotlib.pyplot as plt
from matplotlib.pyplot import figure
from sklearn.decomposition import PCA
from scipy.stats.distributions import norm

class SAnalyzer:
    def __init__(self, model_file):
        # store the file name in the object
        self.model_file = model_file
        # Load in another SBML model, I randomly picked one and don't know anything
        # about the model, to try to show off how useful this can be.
        r = RR.RoadRunner(model_file)
        # We need this to be able to adjust local rate constants which many models 
        # seem to use to adjust rate constants
        r = RR.RoadRunner(r.getParamPromotedSBML(r.getCurrentSBML()))
        # let's not worry about the exact code here, the key is 
        # that it pulls out all the "settable" variables in the 
        # model, as in, all the adjustable parameters
        print("Extracting settable parameter names")
        pids = r.model.getGlobalParameterIds()
        self.settable = []
        for idstr in pids:
            try:
                setattr(r, idstr, 0)
                self.settable.append(idstr)
            except RuntimeError:
                pass
        # Print the parameters too
        r.resetAll()    
        for i in self.settable:
            print("Settable parameter name: {} and value: {}".format(i, getattr(r,i)))
        self.model = r
        # by default we'll vary over all parameters
        self.params_to_vary = self.settable
    
    def simulate(self, *args, **kwargs):
        # just pass the arguments to libRR simulator
        res = self.model.simulate(*args, **kwargs)
        return res 
    
    def set_obs_func(self, func):
        # this is the function that pulls a scalar value from the 
        # libRR result
        self.obs_func = func
    
    def set_varying_parameters(self, to_vary):
        print("we'll be searching over these parameters: {}".format(to_vary))
        self.params_to_vary = to_vary
        
    def get_samples(self, nsamples=None, log=None, scale=None):
        # This "names" need to be the names of the varying parameters list
        # let's do it on everything
        self.ndim = len(self.params_to_vary)
        # following bit allows you to set certain attributes
        # and just call get_samples() without passing in all kwargs
        # or partial kwargs (e.g. just change if log scaled or not)
        if nsamples is not None:
            self.nsamples = nsamples
        if log is not None:
            self.log = log
        if scale is not None:
            self.scale = scale
        # Let's do latin hypercube here
        # Get appropriate number of samples with the correct dimensionality
        self.samples = pyDOE.lhs(self.ndim, samples=self.nsamples)
        # Appropriately set means and stdevs
        # From: https://pythonhosted.org/pyDOE/randomized.html#latin-hypercube
        # We want to center on original parameter values
        means = [getattr(self.model, rate_name) for rate_name in self.params_to_vary]
        if not log:
            for i in range(self.ndim):
                self.samples[:, i] = abs(norm(loc=means[i]+scale, scale=scale).ppf(self.samples[:, i]))
        else:
            means = np.log(means)
            for i in range(self.ndim):
                self.samples[:, i] = abs(norm(loc=means[i]+scale, scale=scale).ppf(self.samples[:, i]))
            self.samples = np.exp(self.samples)
        # let's print some info
        self.model.resetAll()
        # This will print some information about what we will be scanning
        # parameters and initial values, min/max values, average and the width of the distributions
        print("##### Sample statistics #####")
        for i in range(self.ndim):
            print(self.settable[i], getattr(self.model, self.settable[i]))
            print(self.samples[:,i].min(), self.samples[:,i].max())
            print(np.average(self.samples[:,i]), np.std(self.samples[:,i]))
        return self.samples
    
    def simulate_samples(self, *args, **kwargs):
        # you can pretend this is the same interface as 
        # librr simulate command except you can pass in 
        # samples=[..., [ith parameter values], ...] and it will
        # override the samples pulled with get_samples method
        if "samples" in kwargs:
            samples = kwargs.pop("samples")
            if samples is not None:
                self.samples = samples
        results = []
        # And now we simulate the LH samples
        for isamp, samp in enumerate(self.samples):
            # do the good old reset
            self.model.resetAll()
            # set the parameters
            for iid, idstr in enumerate(self.params_to_vary):
                setattr(self.model, idstr, samp[iid])
            # some parameter values and simulation lenghts 
            # won't work, protect our run with a try/except
            try:
                res = self.model.simulate(0, 50, 100)
                results.append(self.obs_func(res))
            except RuntimeError:
                # comment below line if you don't want to see failures
                print("failed to run params {}".format(samp))
                pass
        self.results = np.array(results)
        return self.results
    
    def hist_res(self, results=None, nbins=10):
        # TODO: Add more options to how binning works
        if results is not None:
            self.results = results
        bin_size = (self.results.max() - self.results.min())/nbins
        # basic numpy histogramming
        hist, bins = np.histogram(self.results, bins=nbins)
        # we'll need these for bin indicies
        digi_inds = np.digitize(self.results, bins)
        self.nbins = nbins
        self.hist, self.bins, self.digi_inds, self.bin_size = hist, bins, digi_inds, bin_size
        return self.hist, self.bins, self.digi_inds, self.bin_size
    
    def pca_results(self):
        pcas = {}
        rates = {}
        res = {}
        for i in range(self.nbins):
            inds = self.digi_inds==(i+1)
            # results that are in bin i
            res_i = self.results[inds]
            # And rate constants that correspond to that
            rate = self.samples[inds]
            if len(rate) > 0:
                # Now we gotta normalize this data
                avg = np.average(rate, axis=0)
                rate -= avg
                std = np.average((rate)**2, axis=0)
                rate[:,np.nonzero(std)] /= std[np.nonzero(std)]
                # Now we PCA over this pile
                pcaer = PCA(n_components=self.ndim)
                try:
                    pcaer.fit(rate)
                except: 
                    print("{}th parameter set doesn't work".format(i))
                    continue
                # print("bin {} with mid {}".format(i,xs[i]))
                # print(pcaer.components_)
                # print(pcaer.explained_variance_)
                pcas[i] = pcaer
                rates[i] = rate
                res[i] = res_i
            else:
                print("no data in bin {} with mid {}".format(i,xs[i]))
        self.pcas, self.rates, self.res = pcas, rates, res
        return self.pcas, self.rates, self.res

    def plot_sample_dist(self, outname=None):
        # this allows us to take a look at the sample 
        # distributions 
        fig = figure(figsize=(10,5))
        ax = fig.gca()
        # turn into dataFrame, seaborn likes it
        if self.log: 
            df = pd.DataFrame(np.log(self.samples), columns=self.settable)
        else:
            df = pd.DataFrame(self.samples, columns=self.settable)
        # use seaborn to plot onto the axis
        sbrn_ax = sbrn.violinplot(data=df, ax=ax, color="0.7")
        sbrn_ax.set_xticklabels(sbrn_ax.get_xticklabels(), rotation=30, ha="right")
        sbrn_ax.set_ylim((0,200))
        sbrn_ax.set_xlabel("parameter")
        # 
        if self.log:
            sbrn_ax.set_ylabel("log param value")
        else:
            sbrn_ax.set_ylabel("param value")
        if outname is not None:
            plt.savefig(outname)
            plt.close()
         
    def plot_res(self, res, outname=None):
        # Let's try plotting some
        for name in res.colnames:
            if name != "time":
                sbrn.lineplot(res["time"], res[name], label="{}".format(name))
        plt.legend(frameon=False)
        if outname is not None:
            plt.savefig(outname)
            plt.close()

    def find_highest_coef_bin(self):
        coefs = []
        for i in self.pcas.keys():
            pca_i = self.pcas[i]
            # last component in the bin
            comp = pca_i.components_[-1]
            # projection of the samples on the component
            projs = self.samples.dot(comp)
            # correlation of the projections to results
            c_coef = np.corrcoef(projs, self.results)
            coefs.append(c_coef[0][1])
            print("key {}, coefficient: {}".format(i, c_coef[0][1]))

        self.corr_coefs = coefs
        # find the bin with the highest correlation coefficient
        self.best_bin = coefs.index(max(coefs))
    
    def plot_correlation(self, outname=None):
        i = self.best_bin
        # Get the PCA for the bin with it
        pca_i = self.pcas[i]
        res_i = self.res[i]
        rate_i = self.rates[i]
        
        n_dims = rate_i.shape[1]
        fig = plt.figure(figsize=(9, 7))
        
        for icomp,comp in enumerate(pca_i.components_[-6:]):
            # try zeroing out values below a treshold 
            #comp[abs(comp)<1e-2] = 0
            projs = self.samples.dot(comp)
            # numpy.corrcoef(x, y=None, rowvar=True, bias=<no value>, ddof=<no value>)
            c_coef = np.corrcoef(projs, self.results)
            print(icomp, c_coef[0][1])
            H, xe, ye = np.histogram2d(projs, self.results, bins=25)
            H /= H.max()
            X, Y = np.meshgrid(xe, ye)
            ax = fig.add_subplot(int("23"+str(icomp+1)), title='PCA {}'.format(icomp))
            ax.ticklabel_format(style='sci', axis='both', scilimits=(0,0))
            pm = ax.pcolormesh(X,Y,H, vmax=0.5, cmap=plt.get_cmap("magma"))
        
        fig.subplots_adjust(left=0.08, right=0.825, wspace=0.3)
        cbar_ax = fig.add_axes([0.85, 0.15, 0.05, 0.7])
        cbar = fig.colorbar(pm, cax=cbar_ax)
        cbar.ax.set_ylabel('frequency (%)')
        fig.text(0.5, 0.01, 'projection', ha='center')
        fig.text(0.0001, 0.5, 'response', va='center', rotation='vertical')
        # plt.tight_layout()
        if outname is not None:
            plt.savefig(outname)
            plt.close()

    def plot_scaling(self, outname=None):
        l_comp = self.pcas[self.best_bin].components_[-1]
        print("best performing PCA loadings: {}".format(l_comp))
        for ilam, lam in enumerate(np.linspace(0, 1, num=10)):
            self.model.resetAll()
            for iset, setname in enumerate(self.settable):
                cval = getattr(self.model, setname)
                setattr(self.model, setname, cval+(lam*l_comp[iset]))
                # print("parameter {} is being set to {} from {}".format(setname,  str(cval+(lam*l_comp[iset]), str(cval))))
            res = self.simulate(0, 5.0, 1000)
            plt.plot(res["time"], res["[I2]"], label="{}".format(lam))
        plt.xlabel("time")
        plt.ylabel("[I1]")
        plt.legend(frameon=False)
        if outname is not None:
            plt.savefig(outname)
            plt.close()

    def plot_hist(self, outname=None):
        xs = [(self.bins[i]+self.bins[i+1])/2.0 for i in range(len(self.bins)-1)]
        plt.bar(xs, self.hist, width=self.bin_size)
        plt.ticklabel_format(style='sci', axis='both', scilimits=(0,0))
        plt.xlabel("response")
        plt.ylabel("frequency")
        if outname is not None:
            plt.savefig(outname)
            plt.close()


if __name__ == "__main__":
    # Loading the model
    sa = SAnalyzer("BIOMD{:010d}.xml".format(57))
    # check the results
    res = sa.simulate(0,5,100)
    sa.plot_res(res)
    # Getting samples
    
    # we'll need a function that will take the librr result 
    # array and return what we are looking for
    def calc_obs(result):
        # from a result array, calculate some scalar response/observable
        return result["[I1]"].max()
    # setting the internal observable function
    sa.set_obs_func(calc_obs)
    
    # stuff we want to search over can be defined here
    to_vary = sa.settable[:]
    # set which parameters we want to vary     
    sa.set_varying_parameters(to_vary)
    
    # get parameter samples, uses latin hypercube
    samples = sa.get_samples(nsamples=1000, log=False, scale=20)
    
    # plot sample distributions
    sa.plot_sample_dist(outname="all_samples.png")

    # ### Simulating samples
    
    # simulate samples behave almost identical to 
    # libRR simulate command EXCEPT you can pass in your 
    # own samples with samples=[...] keyword argument as
    # well, if you have another sampling scheme. Currently
    # only latin hypercube, with or without log scaling is 
    # implemented.
    sa.simulate_samples(0, 5, 100)
    # some statistics on the results acquired
    print(sa.results[0:3], len(sa.results), max(sa.results), min(sa.results))
    
    # ## Past this is analysis
    
    # run this only once if you want to log transform your results
    sa.results = np.log(sa.results)
    
    # Get the histogram of results
    # first we want to log transform the results
    nbins = 10
    hist, bins, digi_inds, bin_size = sa.hist_res(nbins=nbins)
    sa.plot_hist()
    
    # PCA results in each histogram bin
    pcas, rates, res = sa.pca_results()
    
    # this finds the bin with highest correlation coefficient
    sa.find_highest_coef_bin()
    # this plots the correlation in that bin
    sa.plot_correlation()
    # this plots the control we got from that PCA
    sa.plot_scaling()
