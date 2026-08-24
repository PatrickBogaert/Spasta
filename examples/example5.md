<img src="../images/logo&text.png" width=400px>

---

# [&uarr;](../README.md) Spasta.jl - Examples

[index](./index.md)&nbsp;| 
[example 1](./example1.md)&nbsp;| 
[example 2](./example2.md)&nbsp;| 
[example 3](./example3.md)&nbsp;| 
[example 4](./example4.md)&nbsp;| 
[example 5](./example5.md)&nbsp;| 
[example 6](./example6.md)&nbsp;| 
[example 7](./example7.md)&nbsp;| 

## Stochastic simulations (example 5)

In this example, the user is invited to get familar with stochastic methods for simulating spatial data. The aim is to generate realistic realizations of a random field by accounting for the spatial dependence as modeled by (cross-)covariograms. The simplest case occurs where the only information to be accounted for is the spatial dependence (unconditional simulation). A more elaborate case occurs where conditioning on known values at a set of locations is also needed (conditional simulations). Although there is no standardized way of conducting simulations in general, typical prior steps involve:

* estimating the spatial dependence using (cross-)(co)variograms
* modeling (jointly) this spatial dependence
* defining a simulation grid (if relevant)

These steps have been illustrated in [example 4](./example4.md) when using optimal stochastic prediction methods. The corresponding lines of code will be included here for the sake of completeness, but they will not be discussed anymore. 

### Unconditional simulations

[&uarr;](#top)
Let us illustrate the use of unconditional simulations by comparing the patterns that are associated with distinct covariogram models. The first one selected here is the widely used exponential covariogram, associated with continuous but non differentiable random fields. The second one is the more peculiar Gaussian covariogram, associated with continuous and infinitely differentiable random fields. Let us define and visualize the corresponding models (a very small nugget effect is added to the Gaussian covariogram to avoid numerical complications):
```julia
julia> modname1="expoC";              # exponential covariogram model
       modpar1=[1 0.5];               # range is equal to 0.5
       modname2=["nugC","gaussC"];    # Gaussian covariogram model (with regularization)
       modpar2=[1e-6,[1 0.5]];        # range is equal to 0.5
       d=collect(0:0.02:1);
       c1=model(d,modname1,modpar1);  # compute covariogram values at distances d
       c2=model(d,modname2,modpar2);
       h=plot(d,[c1,c2];
              xlabel="distance d", ylabel="covariogram C(d)",
              label=["expoC()" "gaussC()"]);
       display(h);
```
Let us create a regular grid over the unit square, where simulated values will be obtained for both covariogram models:
```julia
julia> x=y=collect(0:0.025:1);        # select 41 locations along each axis
       (ck,X,Y)=grid2D(x,y);          # create the grid nodes
       nx=length(x); ny=length(y); 
```
Let us now do few simulations for both models:
```julia
julia> nsim=6; 
       zsim1=simuchol(ck,modname1,modpar1;nsim);
       zsim2=simuchol(ck,modname2,modpar2;nsim);
```
From a  visual comparison of the corresponding simulations, it is clear that the spatial patterns associated with these covariogram models are dramatically different.
```julia
julia> h1=plot(layout=(2,3));      # set up for two figure with 2 by 3 subplots
       h2=plot(layout=(2,3));        
       for i in 1:6                # loop over the first 6 simulations
          Zsim1i=reshape(zsim1[:,i],ny,nx);
          Zsim2i=reshape(zsim2[:,i],ny,nx);
          heatmap!(h1,subplot=i,x,y,Zsim1i;
                   colorbar=false,
                   title="expoC() - simulation $i");
          heatmap!(h2,subplot=i,x,y,Zsim2i;
                   colorbar=false,
                   title="gaussC() - simulation $i");          
       end
       plot!(h1,size=(1200,800));   # change the size of the figures
       plot!(h2,size=(1200,800));
       display(h1); display(h2);
```
There exists an almost infinite variety of covariogram models, and some of them are even able to reproduce different kind of patterns depending on the selection for their parameters. Type
```julia
julia> content();
```
and look at the **MODELS** section for a list of available covariogram models.

### Conditional simulations

[&uarr;](#top)
As in [example 2](./example2.md), let us load the [Dyle river](../datasets/index.md#dyle-river) dataset by focusing on the mean calcium concentrations over the various years:

```julia
julia> filepath=datasetpath("DyleRiver_Ca.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
       c=M[:,2:3]; Z=M[:,4:end];  # extract concentrations for all years
       z=mean(Z,dims=2);          # average them over the years 
       z=vec(z);                  # convert the column array to a vector
```
Estimating and modeling the variogram is obtained with
```julia
julia> cl=collect(0:1:15);                 # set limits of distance classes
       disp=true;                          
       (d,va,o,h)=variogram(c,z,cl;disp);  # estimate variogram
       modname=["nugV","spherV"];          # choose variogram models
       modpari=[300,[1000 10]];            # set initial values for parameters
       (modpar,h2)=modelfit(d,va,o,modname,modpari;h);  
```
Let us now define and display a prediction/simulation grid, along with sampled locations overlaid on it:
```julia
julia> x=collect(6:0.5:32); y=collect(8:0.5:32);
       (ck,X,Y)=grid2D(x,y);                        # create the grid nodes
       nx=length(x); ny=length(y); 
       h=scatter(ck[:,1],ck[:,2];markershape=:+);   # display the grid nodes
       scatter!(h,c[:,1],c[:,2]);                   # add Ca locations on top of them
       kwargs=(aspect_ratio=:equal,
               xlim=(6,32),ylim=(8,32),
               xlabel="Easting [km]",ylabel="Northing [km]");    
       plot!(h;kwargs...,legend=false,title="Prediction grid");
       display(h);
```
For the sake of reference, let us draw the map of predicted calcium concentrations using kriging:
```julia
julia> dmax=Inf;     # select all locations whatever their distance
       nmax=Inf;     # keep all of them
       poly=0;       # use ordinary kriging (i.e., the mean is a constant)
       verb=true
       (zk,vk)=kriging(ck,c,z,modname,modpar,dmax,nmax;poly,verb);    
       Zk=reshape(zk,ny,nx);
       h=heatmap(x,y,Zk;kwargs...,
                 title="Ca - predicted values", 
                 colorbar_title="mg/L");
       scatter!(h,c[:,1],c[:,2];markercolor=:green,legend=false);
       display(h);
```
Let us do a thousand conditional simulations over the same grid. Covariogram models that are equivalent to the variogram models need to be used. As conditional simulations are assuming that the conditioning values are zero-mean centered, it is also needed to properly account for the mean of the concentrations:
```julia
julia> modname=["nugC","spherC"];  # switch from variogram to covariogram models
       m=mean(z);                  # compute mean calcium concentration
       zr=z .- m;                  # compute residual concentrations
       nsim=1000;
       zsim=simucholcond(ck,c,zr,modname,modpar;nsim);
       zsim=zsim .+ m;             # add back mean concentration
```
To get an idea about the variability among simulations, let us draw the first few ones:
```julia
julia> h=plot(layout=(2,3));       # set up for a figure with 2 by 3 subplots
       for i in 1:6                # loop over the first 6 simulations
          Zsimi=reshape(zsim[:,i],ny,nx);
          heatmap!(h,subplot=i,x,y,Zsimi;kwargs,
                   colorbar=false,
                   title="simulation $i");
          scatter!(h,subplot=i,c[:,1],c[:,2];markercolor=:green,legend=false);
       end
       plot!(h,size=(1200,800));   # change the size of the figure
       display(h);
```
As expected, the mean of these conditional simulations converges to the predicted values obtained from kriging:
```julia
julia> msim=mean(zsim,dims=2);     #  average over the columns of zsim
       Msim=reshape(msim,ny,nx);
       h=heatmap(x,y,Msim;kwargs...,
                 title="Ca - mean of simulations",
                 colorbar_title="mg/L");
       scatter!(h,c[:,1],c[:,2];markercolor=:green,legend=false);
       display(h);
```

### Going further

[&uarr;](#top)
For the sake of brevity, unconditional and conditional simulations have been illustrated here using only the `simuchol()` and `simucholcond()` functions, respectively. Both functions rely on computationally demanding Choleky decompositions of covariance matrices, that can become untractable when a large number of locations is involved. In these cases, the `simuseq()` and `simuseqcond()` functions are useful alternatives, thanks to their sequential handling of the simulation procedure.
