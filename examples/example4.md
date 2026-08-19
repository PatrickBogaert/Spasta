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

## Spatial prediction: optimal stochastic methods (example 4)

In this example, the user is invited to get familar with an optimal prediction method named (co)kriging, also known as the Best Linear Unbiased Predictor (BLUP). The aim is to predict at best the value of a variable at unsampled locations based on neighbouring known values. The simplest case is the situation where a single variable is at hand (univariate case). This is easily generalized to the case of several variables (multivariate case). Although there is no standardized way of conducting such predictions, typical steps prior to using (co)kriging involve:

* estimating the spatial dependence using (cross-)(co)variograms
* modeling (jointly) this spatial dependence
* defining a prediction grid

These steps have been illustrated in [example 2](./example2.md) and [example 3](./example3.md). The corresponding lines of code will be included here for the sake of completeness, but they will not be discussed anymore. 

### The univariate case

[&uarr;](#top)
As for the case of stationary data in [example 3](./example3.md), let us first focus on chromium concentrations from the [Swiss Jura](../datasets/index.md#swiss-jura) dataset:

```julia
julia> filepath=datasetpath("SwissJura.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
       c=M[:,1:2]; z=M[:,9];
```
Estimating and modeling the variogram is obtained with

```julia
julia> cl=collect(0:0.1:2);                # set limits of distance classes
       disp=true;                          
       (d,va,o,h)=variogram(c,z,cl;disp);  # estimate variogram
       modname=["nugV","expoV"];  
       modpari=[20,[90 0.6]];              # set initial values for parameters
       (modpar,h2)=modelfit(d,va,o,modname,modpari;h);  
       display(h2);                        # display fitted model
```
Let us now define and display the prediction grid, along with sampled locations overlaid on it:
```julia
julia> x=collect(0.3:0.05:5.1); y=collect(0.3:0.05:5.9);
       (ck,X,Y)=grid2D(x,y);                        # create the prediction grid
       nx=length(x); ny=length(y);
       h=scatter(ck[:,1],ck[:,2];markershape=:+);   # display the prediction grid nodes
       scatter!(h,c[:,1],c[:,2]);                   # add Cr locations on top of them
       kwargs=(aspect_ratio=:equal,
               xlim=(0.3,5.1),ylim=(0.3,5.9),
               xlabel="Easting [km]",ylabel="Northing [km]",
               size=(600,600));    
       plot!(h;kwargs...,legend=false,title="Prediction grid");
       display(h);
```
What is sought for are the predictions `zk` at locations `ck` based on known values `z` at locations `c`, using the variogram model contained in `modname` and `modpar`:
```julia
julia> dmax=Inf;     # select all locations whatever their distance
       nmax=15;      # but keep only the 15 closest ones
       poly=0;       # use ordinary kriging (i.e., the mean is a constant)
       verb=true     # print the count of predicted values
       (zk,vk)=kriging(ck,c,z,modname,modpar,dmax,nmax;poly,verb);    
```
where `vk` is the prediction variance. Maps for `zk` and `vk` values can now be drawn:
```julia
julia> Zk=reshape(zk,ny,nx); Vk=reshape(vk,ny,nx);
       h1=heatmap(x,y,Zk;kwargs...,
                         title="Cr - predicted values", 
                         colorbar_title="ppm");
       h2=heatmap(x,y,Vk;kwargs...,
                         title="Cr - prediction variances",
                         colorbar_title="ppm^2");
       display(h1);display(h2);
```
Let us slightly improve the map by neutralizing predicted values associated with high prediction variances (i.e., predicted values located far away from known ones):
```julia
julia> ishighvar=(vk.>0.8*max(vk...));   # threshold is 80% of max. prediction variance
       zk[ishighvar].=NaN;               # convert corresponding values to NaN 
```
Let us now redraw the map with locations `c` overlaid on it:
```julia
julia> Zk=reshape(zk,ny,nx);
       h1=heatmap(x,y,Zk;kwargs...,
                         title="Cr - predicted values (kriging)", 
                         colorbar_title="ppm");
       scatter!(h1,c[:,1],c[:,2];legend=false,markercolor=:green);
       display(h1);
```

### The multivariate case

[&uarr;](#top)
As for the case of multivariate data in [example 3](./example3.md), let us now focus on cobalt and chromium concentrations from the [Swiss Jura](../datasets/index.md#swiss-jura) dataset:

```julia
julia> filepath=datasetpath("SwissJura.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
       c=M[:,1:2]; Z=M[:,8:9];head=head[8:9];
       (cz,z,idx)=coll2czidx(c,Z); 
```
where `idx` values equal to 1 are associated with cobalt, while values equal to 2 are associated with chromium. Estimating and modeling jointly (cross)-variograms is obtained with
```julia
julia> cl=collect(0:0.1:2);   # set classes limits
       disp=true;            
       output="va";           # (cross)variograms are wanted
       (D,Va,O,h)=coreg(cz,z,idx,cl;output,disp);  
       modname=["nugV","spherV","spherV"]       # set modname for variograms
       modpar=[1,[1,0.5],[1,1.3]]               # set initial parameters 
       (A,h2)=coregfit(D,Va,O,modname,modpar;h) # fit the LMC
       display(h2);
```
Using the same prediction grid as before, the predicted values of chromium using cokriging are now given with
```julia
julia> nk=size(ck,1);          # get the number of grid nodes
       idxk=Int.(2*ones(nk));  # chromium values are predicted for all nodes
       dmax=Inf;               # select all locations whatever their distance
       nmax=30;                # but keep only the 30 closest ones
       (zk2,vk2)=kriging(ck,cz,z,modname,modpar,dmax,nmax;idxk,idx,A,verb);
```
Drawing the map by neutralizing predicted values with high prediction variances is done with
```julia
julia> ishighvar=(vk2.>0.8*max(vk2...));  # threshold is 80% of max. prediction variance
       zk2[ishighvar].=NaN;               # convert corresponding values to NaN 
       Zk2=reshape(zk2,ny,nx);
       h1=heatmap(x,y,Zk2;kwargs...,
                         title="Cr - predicted values (cokriging)", 
                         colorbar_title="ppm");
       scatter!(h1,c[:,1],c[:,2];legend=false,markercolor=:green);
       display(h1);
```
Clearly, maps of predicted values and prediction variances for kriging and cokriging are very similar here, as cobalt and chromium values are known at the same set of locations; cobalt concentrations do not convey much additional information.

### Going further

[&uarr;](#top)
The `kriging()` function is covering other cases that are going far beyond the simple distinction between the univariate and multivariate cases that were illustrated here. See the corresponding help for more information. Other functions for optimal prediction are also available for dedicated tasks. Type
```julia
julia> content();
```
and look at the **PREDICTION** section for more information about them.