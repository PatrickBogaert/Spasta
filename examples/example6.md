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

## Spatial prediction: measurement errors (example 6)

In this example, the user is invited to go beyond the classical optimal stochastic prediction methods illustrated in [example 4](./example4.md). The aim is to account for uncertainties about the values that are at hand, which have so far been considered as error-free in all previously presented prediction methods. This requires a modification of the stochastic methods to properly handle these errors. The discussion will be restricted to uncertainties that are modeled as Gaussian distributions, which are unambiguously defined by their mean and variance.

### Measurements variability

[&uarr;](#top)
Let us load the [Virginia water](../datasets/index.md#virginia-water) dataset by focusing on the pH values:
```julia
julia> filepath=datasetpath("VirginiaWater_pH.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
```
Let us build the corresponding array `c` of coordinates and the vectors `z` and `v` for the mean and variance of the measurements, respectively (a simple universal transverse Mercator projection is used here):
```julia
julia> c=M[:,1:2]; c=utm(c)/1000;   # coordinates are given in km
       z=M[:,5]; v=M[:,6].^2;
       n=length(z);
```
In parallel, let us load the polygon for the Virginia state border using the same projection:
```julia
julia> filepath=datasetpath("VirginiaPolygon.csv");
       (df,B,head)=csv2cleandata(filepath);
       border=B[:,1:2]; border=utm(border)/1000;
       xborder=border[:,1]; yborder=border[:,2];
```
A spatial plot shows that many pH values cover the entire state of Virginia (except for the Chesapeake Bay area, an estuary located on the east border of the state):
```julia
julia> h=plot(); (width,height)=h[:size];   # get the default size of a plot

       kwargs=(aspect_ratio=:equal,         # set default attributes for the maps
       xlim=(250,1010),ylim=(4050,4400),
       xlabel="Easting [km]",ylabel="Northing [km]",
       size=[1.8*width,1.2*height],
       left_margin=5mm,bottom_margin=5mm);

       h=colorplot(c,z;markersize=4,title="pH",kwargs...);
       h=polygonplot(xborder,yborder,h);
       display(h);
```
The `z` and `v` vectors characterize the distribution of pH values over time at the `c` locations. If we are interested in a purely spatial prediction of pH values, we thus need to account for this temporal variability to make this prediction as relevant as possible. Using the coefficient of variation CV (i.e., the ratio of the standard deviation to the mean), the relative importance of pH variability can be visualized using a histogram:
```julia
julia> cv=M[:,6]./M[:,5];
       h=histogram(cv;xlabel="Coeff. of variation",ylabel="Count",legend=false);
       display(h);
```

### Variogram estimation

[&uarr;](#top)
The estimation of the variogram should ideally be based on error-free values. However, such values are not numerous enough in our dataset to allow a reliable estimation of the variogram. This strict requirement is relaxed here by using a subset of values with CV<2.5% to limit the impact of the uncertainties on the variogram estimation:
```julia
julia> c_low=c[cv.<0.025,:]; z_low=z[cv.<0.025];
       n_low=length(z_low);
       display(["initial sample size: n=$n"; 
                "subset sample size:  n=$n_low"]);
```
Let us estimate and model the variogram from this subset of values:
```julia
julia> cl=collect(0:2:100); disp=true;
       (d,va,o,h)=variogram(c_low,z_low,cl;disp);

       modnameV=["nugV","spherV"];
       modpar=[0.04,[0.64,30]];
       plot!(h,d,model(d,modnameV,modpar);
             xlabel="Distance [km]",linecolor=:red);
       display(h);
```

### Spatial prediction

[&uarr;](#top)
We now have all the relevant information to conduct a spatial prediction. Let us define the prediction grid by choosing a node spacing of 4 km:
```julia
julia> x=collect(263:4:955); y=collect(4060:4:4388);
       (ck,X,Y)=grid2D(x,y);
       nx=length(x); ny=length(y);
```
If the information about the variability of the pH values is (abusively) discarded, a classical kriging prediction can be used:
```julia
julia> modname=["nugC","spherC"];
       dmax=30; nmax=25; verb=true;
       (zk,vk)=kriging(ck,c,z,modname,modpar,dmax,nmax;verb);

       Z=reshape(zk,ny,nx);
       h=heatmap(x,y,Z;title="kriging for pH",kwargs...);
       h=polygonplot(xborder,yborder,h;alphaout=1);
       display(h);
```
However, accounting for this variability is more appropriate. This can be done using another approach known as kriging with measurement errors:
```julia
julia> (zkME,vkME)=krigingME(ck,c,z,v,modname,modpar,dmax,nmax;verb);

       Z=reshape(zkME,ny,nx);
       h=heatmap(x,y,Z;title="krigingME for pH",kwargs...);
       h=polygonplot(xborder,yborder,h;alphaout=1);
       display(h);
```
Although the resulting prediction maps might look similar at first sight, a more careful examination shows that this second map is less contrastive than the first one. This is expected, as pH values are not error-free, and each value conveys less information than its error-free counterpart. This can be verified using a map based on the corresponding prediction variances, where `vk_ME` is never lower than `vk`:
```julia
julia> vkratio=(vkME .- vk)./vkME;
       V=reshape(vkratio,ny,nx);
       h=heatmap(x,y,V;title="Relative difference of prediction variances",kwargs...);
       h=polygonplot(xborder,yborder,h;alphaout=1);
       display(h);
```

### Going further

[&uarr;](#top)
As was the case for the `kriging()` function in [example 4](./example4.md), the `krigingME()` function covers other cases that go far beyond the simple illustration given above. Refer to the corresponding help for more information. When non-Gaussian distributions of measurement errors must be accounted for, the best predictor is not a linear predictor anymore, and there is generally no closed-form analytical expression for this predictor.
