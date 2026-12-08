<img src="../images/logo&text.png" width=400px>

---

# [&uarr;](../README.md) Spasta.jl - Examples

[index](./index.md)&nbsp;| 
[1](./example1.md)&nbsp;| 
[2](./example2.md)&nbsp;| 
[3](./example3.md)&nbsp;| 
[4](./example4.md)&nbsp;| 
[5](./example5.md)&nbsp;| 
[6](./example6.md)&nbsp;| 
[7](./example7.md)&nbsp;| 
[8](./example8.md)&nbsp;| 

## Spatial prediction: heuristic methods (example 2)

In this example, the user is invited to get familar with a few pragmatic prediction methods that are not necessarily optimal in a stochastic sense, but that are typically fast and easy to implement. These heuristic approaches can be used either as a substitute for more elaborate methods for handling simple tasks, or as initial guess predictions before considering more demanding methods.

### Loading data

[&uarr;](#top)
Let us first load the [Dyle river](../datasets/index.md#dyle-river) dataset by focusing on the calcium concentrations:

```julia
julia> filepath=datasetpath("DyleRiver_Ca.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
```
Let us build the corresponding array `c` of coordinates and vector `z` of average calcium concentrations from 1975 to 1983:
```julia
julia> c=M[:,2:3]; Z=M[:,4:end];  # extract concentrations for all years
       z=mean(Z,dims=2);          # compute their average over the years 
       z=vec(z);                  # convert the column array to a vector
```

### Visualizing data

[&uarr;](#top)
A well-formatted figure showing the spatial distribution of the mean concentrations is obtained with
```julia
julia> kwargs=(title="Calcium",legend=false,
               xlim=(6,32),ylim=(8,32),aspect_ratio=:equal,
               xlabel="Easting [km]",ylabel="Northing [km]",
               colorbar_title="mg/L");    
       h=colorplot(c,z;markersize=6,kwargs...);
       display(h);
```

### Creating a prediction grid

[&uarr;](#top)
When the goal is to map the value of a variable over a geographical area, this is usually achieved by predicting these concentrations at the nodes of a grid. Let us create a regular grid with a 0.25 km spacing along both axes:
```julia
julia> x=collect(6:0.25:32); y=collect(8:0.25:32);
       (ck,X,Y)=grid2D(x,y);
       nx=length(x); ny=length(y);   # the grid size is nx × ny
```
Let us then display the nodes of the grid `ck` alongside the locations `c` of the calcium measurements:
```julia
julia> h=scatter(ck[:,1],ck[:,2];markershape=:+);   # display the prediction grid nodes
       h=scatter!(h,c[:,1],c[:,2];kwargs...);       # add Ca locations on top of them
       display(h);                                  # display the object
```

### Nearest-neighbour

[&uarr;](#top)
The simplest heuristic prediction technique is probably the nearest-neighbour (NN) method (also known as Voronoi or Thiessen polygonation), where the closest value is used as the predicted value:
```julia
julia> verb=true; # print the count of predicted values
       zk=nearestneigh(ck,c,z;verb);
```
The resulting map illustrates why the NN method is also referred to as a polygonation:
```julia
julia> Z=reshape(zk,ny,nx);                  # reshape to a ny × nx array
       h=heatmap(x,y,Z);                     # use a heatmap and put in a Plots object
       scatter!(h,c[:,1],c[:,2];kwargs...);  # add the calcium locations on top of it
       scatter!(h;title="Ca (NN)");          # add a title
       display(h);                           # display the object
```

### Inverse distance weighting

[&uarr;](#top)
A popular and more elaborate method is inverse distance weighting (IDW), where the weights assigned to the locations decrease with the inverse of their distance to the prediction location. The rate of decrease of these weights depends on a `pow` parameter:
```julia
julia> dmax=Inf; nmax=Inf;       # keep all values whatever their distance
       pow=1;                    # set pow to an arbitrary value equal to 1
       zk=invdist(ck,c,z,dmax,nmax,pow;verb);  # IDW prediction
       Z=reshape(zk,ny,nx);                    # reshape to a ny × nx array
       h=heatmap(x,y,Z);                       # use a heatmap and put in an Plots object
       scatter!(h,c[:,1],c[:,2];kwargs...);    # add calcium locations to it
       scatter!(h;title="Ca (IDW; pow=1)");    # add a title
       display(h);                             # display the object
```

It is worth noting that IDW  yields the same results as NN when `pow`&rarr; &infin;, whatever the choice for `dmax` and `nmax`, as long as there is at least one value in the spatial neighbourhood.

### Kernel smoothing

[&uarr;](#top)
Both NN and IDW predictions share the property of exactness, i.e. if a prediction is made at a location where the value is known, the predicted value is the known value at that location. This is not always desirable, particularly when the available values are affected by uncertainties. A kernel smoothing (KS) approach can mitigate this issue to some extent:
```julia
julia> dmax=Inf; nmax=Inf;       # keep all values whatever their distance
       s=1.5;                    # set length scale equal to 1.5
       zk=kernelsmoothing(ck,c,z,dmax,nmax,s;verb);
       Z=reshape(zk,ny,nx);                   # reshape to a ny × nx array
       h=heatmap(x,y,Z);                      # use a heatmap and put in an Plots object
       scatter!(h,c[:,1],c[:,2];kwargs...);   # add the calcium locations on top of it
       scatter!(h;title="Ca (KS; s=1.5)");    # add a title
       display(h);
```
where `s` is a parameter that must be tuned to a value of 1.5 (details not shown here).

### Local regression

[&uarr;](#top)
A generalization of the KS method is local regression (LR; also known as Locally Estimated Scatterplot Smoothing (LOESS) or Savitzky-Golay filtering), a popular method for smoothing spatial and temporal data, based on weighted regression with KS weights:
```julia
julia> dmax=Inf; nmax=Inf;       # keep all values whatever their distance
       s=1.5;                    # set length scale equal to 1.5
       deg=[0 0;0 0];            # set polynomial degrees equal to 0 for both axes
       (zk,vk)=localregression(ck,c,z,dmax,nmax,s,deg;verb);
       Z=reshape(zk,ny,nx);                   # reshape to a ny × nx array
       h=heatmap(x,y,Z);                      # use a heatmap and put in an Plots object
       scatter!(h,c[:,1],c[:,2];kwargs...);   # add the Ca locations on top of it
       scatter!(h;title="Ca (LR; s=1.5, deg=[0 0;0 0])");  # add a title
       display(h);
```
As comparison of the two last figures shows that using LR with a zero-degree polynomial along both axes (i.e., a single constant) is formally equivalent to KS. Differences between the two methods emerge only when higher-degree polynomials are used.

### Cross-validating the predictions

[&uarr;](#top)
Prediction methods like IDW, KS and LR rely on the use of a parameter that can to be optimized for getting the best possible predictions. E.g., IDW  is making use of a `pow` parameter that can be chosen for minimizing the root mean square error (RMSE) of the predictions. On can rely on a Leave-one-out Cross-validation (LOOCV) approach for that goal, by testing various choices for `pow`:
```julia
julia> powvec=collect(1:0.2:3);           # pow values are in [1,3] by steps of 0.2
       nvec=length(powvec); rmsevec=[];   # initialize vector of RMSE values
       dmax=Inf; nmax=Inf;                
       for i in 1:nvec                    # loop over possible values for pow
           printcount(i,nvec)             # display the count
           (_,rmse)=crossvalid(invdist,[],c,z,dmax,nmax,powvec[i]); # do the LLOCV
           push!(rmsevec,rmse);           # push RMSE value in vector
       end
       display([powvec rmsevec])          # display the results
       h=plot(;xlabel="pow",ylabel="RMSE",legend=:none); # set the labels for the plot
       plot!(h,powvec,rmsevec);           # plot the curve
       scatter!(h,powvec,rmsevec);        # plot the points over the curve
       display(h);                        # display the object
```

This yields an optimal value of `pow=2.2`. A visual comparison with the previously map obtained when `pow=1` highlights the impact of this modification:
```julia
julia> dmax=Inf; nmax=Inf;       # keep all values whatever their distance
       pow=2.2;                  # set pow to its optimal value of 2.2
       zk=invdist(ck,c,z,dmax,nmax,pow;verb);  # IDW prediction
       Z=reshape(zk,ny,nx);                    # reshape to a ny × nx array
       h=heatmap(x,y,Z);                       # use a heatmap and put in an Plots object
       scatter!(h,c[:,1],c[:,2];kwargs...);    # add the calcium locations on top of it
       scatter!(h;title="Ca (IDW; pow=2.2)");  # add a title
       display(h);                             # display the object
```

### Going further

[&uarr;](#top)
The main heuristic prediction methods have been illustrated above. See also `gwregression()` for another popular method that extends the idea of LR by accounting for variables other than spatial coordinates (this is not a heuristic method when formal statistical inference is conducted on these variables).
