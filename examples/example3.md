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

## Spatial dependence estimation and modeling (example 3)

In this example, the user is invited to get familar with the assessment of spatial dependence in a dataset by using variograms and covariograms. The classical estimators are assuming that data can reasonably be considered as first-order stationary (i.e., the mean is spatially constant). When this is not the case, the mean needs to be estimated and substracted first before processing further. Both situations will be illustrated. Finally, the estimation and modeling of the (co)variograms will be extended to the multivariate case, i.e., when several variables are at hand at the same time.

* [The case of stationary data](#the-case-of-stationary-data)
* [The case of nonstationary data (1/2)](#the-case-of-nonstationary-data-12)
* [The case of nonstationary data (2/2)](#the-case-of-nonstationary-data-22)
* [The multivariate case](#the-multivariate-case)

### The case of stationary data

[&uarr;](#top)
Let us load the [Swiss Jura](../datasets/index.md#swiss-jura) dataset by focusing on the chromium concentrations first:
```julia
julia> filepath=datasetpath("SwissJura.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
```
Let us build the correponding array `c` of coordinates and vector `z` of chromium concentrations:
```julia
julia> c=M[:,1:2]; z=M[:,9];
```

An overview of the spatial distribution of chromium concentrations is obtained with
```julia
julia> kwargs=(title="Chromium",legend=false,aspect_ratio=:equal,
               xlim=(0.3,5.1),ylim=(0.3,5.9),
               xlabel="Easting [km]",ylabel="Northing [km]",
               colorbar_title="ppm");    
       h=colorplot(c,z;markersize=6,kwargs...);  # put the result in an Plots object
       plot!(h;size=(600,600));                  # increase the default size
       display(h);                               # display the object
```
As there is no indication of a spatially non constant mean, (co)variograms can be estimated and modeled using these raw values.

#### Estimating (co)variograms

[&uarr;](#top)
Let us start by the estimation of the covariogram:

```julia
julia> cl=collect(0:0.1:2);                # set limits of distance classes
       disp=true;                          # a display is wanted
       (d,co,o)=covariogram(c,z,cl;disp);  # estimate covariogram
       display([d co o]);                  # display results
```

that shows a clear spatial dependence up to a distance of about 1 km. This is also confirmed from the estimation of the variogram:

```julia
julia> (d,va,o,h)=variogram(c,z,cl;disp);  # estimate variogram (stored in h)
       display([d va o]);                  # display results
```

#### Modeling (co)variograms

[&uarr;](#top)
Modeling variograms and covariograms requires choosing basic models that appropriately reproduce the behaviour of the corresponding estimates. Let us choose a combination of nugget effect `nugV()` and exponential `expoV()` variogram models, along with initial guesses `modpari` for the parameters:

```julia
julia> modname=["nugV","expoV"];  # set the content of modname for a variogram
       modpari=[20,[90 0.6]];     # set the initial values for parameters
       (modpar,h2)=modelfit(d,va,o,modname,modpari;h);   # fit the variogram model
       display(h2);               # display the fitted model
       display(modpar[1]);        # display the nugV() parameter
       display(modpar[2]);        # display the expoV() parameters
```

### The case of nonstationary data (1/2)

[&uarr;](#top)
Let us load the [Belgian temperature](../datasets/index.md#belgian-temperature) dataset:
```julia
julia> filepath=datasetpath("BelgianTemp.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
```
Let us extract the spatial coordinates in an array `c` (in km) and the corresponding altitudes and temperatures in vectors `alt` and `temp`, respectively:
```julia
julia> c=M[:,2:3]/1000; alt=M[:,4]; temp=M[:,5];
```
An overview of the spatial distribution of temperature is obtained with
```julia
julia> kwargs=(title="Temperature",legend=false,aspect_ratio=:equal,
               xlim=(510,800), ylim=(510,750),
               xlabel="Easting [km]",ylabel="Northing [km]",
               colorbar_title="°C");    
       h=colorplot(c,temp;markersize=6,kwargs...); 
       display(h);
```    
One can see a NW-SE temperature gradient that strongly correlates with altitude:
```julia
julia> (cz,z,idx)=noidx2idx(c,alt,c,temp);
       h=scatterplot(cz,z,idx;idxname=["Altitude [m]","Temperature [°C]"]);
       display(h);
```
Assuming a linear relationship between temperature and altitude, it can be estimated and substracted from the initial `temp` values in order to get residual temperatures values `temp0`:
```julia
julia> deg=1;                    # set polynomial degree equal to 1
       X=designmatrix(alt,deg);  # build X matrix for the regression model m=X*b+eps
       (b,Vb,s2)=leastsquares(X,temp);  # estimate regression parameters b
       display(b);               # display estimated intercept and slope
       m=X*b;                    # estimate mean temperature m
       temp0=temp-m;             # calculate residuals temp0
```
We can now predict the mean temperature if we know the altitude (red line):
```julia
julia> kwargs=(xlabel="Altitude [m]",ylabel="Temperature [°C]",legend=false);
       h=scatter(alt,temp;kwargs...);
       plot!(h,alt,m;color=:red);
```
The temperature residuals `temp0` do not exhibit any clear non constan mean:
```julia
julia> h=colorplot(c,temp0;markersize=6,kwargs...); 
       plot!(h,title="Temperature residuals");
       display(h);
```   
Proceeding now with the estimation of the variogram and covariogram yields:
```julia
julia> cl=collect(0:7.5:120);                    # set limits of distance classes
       disp=true;                                # a display is wanted
       (d,va,o)=variogram(c,temp0,cl;disp);      # estimate variogram
       (d,co,o,h)=covariogram(c,temp0,cl;disp);  # estimate covariogram (stored in h)
```
It is not so clear from the variogram estimate, but the covariogram estimate of these temperature residuals seems to indicate a spatial dependence. Let us choose a combination of nugget effect `nugC()` and spherical `spherC()` covariogram models, along with initial guesses `modpari` for the parameters:
```julia
julia> modname=["nugC","spherC"];  # set the content of modname for a covariogram
       modpari=[0.04,[0.03 50]];   # set the initial values for parameters
       (modpar,h2)=modelfit(d,co,o,modname,modpari;h);   # fit the covariogram model
       display(modpar[1]);        # display the nugC() parameter
       display(modpar[2]);        # display the spherC() parameters
```

### The case of nonstationary data (2/2)

[&uarr;](#top)
Let us load the [Wolfcamp aquifer](../datasets/index.md#wolcamp-aquifer) dataset:
```julia
julia> filepath=datasetpath("WolfcampAquifer.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
```
Let us extract the spatial coordinates in an array `c` and the corresponding pizeometric heads in vector `z`:
```julia
julia> c=M[:,1:2]; z=M[:,3];
```
An overview of the spatial distribution of pizeometric heads is obtained with
```julia
julia> kwargs=(title="Piezometric head",legend=false,aspect_ratio=:equal,
               xlim=(-160,120), ylim=(0,190),
               xlabel="Easting [miles]",ylabel="Northing [miles]",
               colorbar_title="feet");    
       h=colorplot(c,z;markersize=6,kwargs...);
       display(h);
```    
where one can see a marked SW-NE gradient. Let us try to model it using a regression model where the 2D spatial coordinates are used as explanatory variables to represent a plane:

```julia
julia> deg=[1 0;0 1];            # set polynomial degree equal to 1 in both directions
       X=designmatrix(c,deg);    # build X matrix for the regression model m=X*b+eps
       (b,Vb,s2)=leastsquares(X,z);  # estimate regression parameters b
       display(b);               # display parameters of the plane
       m=X*b;                    # estimate mean piezometric head
       z0=z-m;                   # calculate residuals z0
```
The residuals `z0` do not exhibit any clear non constan mean:
```julia
julia> h=colorplot(c,z0;markersize=6,kwargs...); 
       plot!(h;title="Temperature residuals");
       display(h);
```   
Proceeding now with the estimation of the variogram and covariogram yields:
```julia
julia> cl=collect(0:10:150);                  # set limits of distance classes
       disp=true;                             # a display is wanted
       (d,co,o)=covariogram(c,z0,cl;disp);    # estimate covariogram 
       (d,va,o,h)=variogram(c,z0,cl;disp);    # estimate variogram (stored in h)
```
Let us finally choose a combination of nugget effect `nugV()` and spherical `spherV()` variogram models, 
along with initial guesses `modpari` for the parameters:
```julia
julia> modname=["nugV","spherV"];  # set the content of modname for a variogram
       modpari=[1e4,[3e4 70]];     # set the initial values for parameters
       (modpar,h2)=modelfit(d,va,o,modname,modpari;h);   # fit the variogram model
       display(modpar[1]);         # display the nugV() parameter
       display(modpar[2]);         # display the spherV() parameters
```

### The multivariate case

[&uarr;](#top)
Let us come back to the [Swiss Jura](../datasets/index.md#swiss-jura) dataset by focusing jointly on cobalt and chromium concentrations:
```julia
julia> filepath=datasetpath("SwissJura.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
       c=M[:,1:2]; Z=M[:,8:9];head=head[8:9];
```
Let us reshape these data for an easier multivariate processing:
```julia
julia> (cz,z,idx)=coll2czidx(c,Z);   # pile up coordinates c and array of values Z
```
One can see that cobalt an chromium are correlated:
```julia
julia> h=scatterplot(cz,z,idx;idxname=head);
       display(h);
```
Thanks to the data reshaping, it is now possible to estimate all (cross-)(co) variograms with a single command line. E.g., for estimating the variograms of cobalt and chromium, along with their cross-variogram:
```julia
julia> cl=collect(0:0.1:2);   # set classes limits
       disp=true;             # a display is wanted
       output="va";           # (cross)variograms are wanted
       (D,Va,O,h)=coreg(cz,z,idx,cl;output,disp);  # estimate them (stored in object h)
```
Although one could fit separately the cobalt and chromium variograms as done before, this is not a good idea if the goal is to use them jointly in a prediction method like cokriging (see next [example 4](example4.md)). Indeed, doing so will generally lead to non valid joint (co)variogram models. Building a valid joint model can be done by relying on the Linear Model of Coregionalization (LMC). Let us choose a nugget effect `nugV()` and two distinct spherical `spherV()` variogram models with ranges equal to 0.5 km and 1.3 km, respectively. The LMC is then directly estimated with
 ```julia
julia> modname=["nugV","spherV","spherV"]   # set the content of modname for variograms
       modpar=[1,[1,0.5],[1,1.3]]           # set the initial values for parameters 
       (A,h2)=coregfit(D,Va,O,modname,modpar;h) # fit the LMC
       display(A[1])    # display the coefficients for nugV()
       display(A[2])    # display the coefficients for SpherV() with range 0.5
       display(A[3])    # display the coefficients for SpherV() with range 1.3
```
The resulting `A`  vector will now be used jointly with `modname` and `modpar` for the subsequent predictions.

### Going further

[&uarr;](#top)
There are numerous functions that are dedicated to the estimation of variograms and covariograms in various situations. Type
 ```julia
 julia> content();
 ```
 and look at the **COVARIOGRAPHY** section for more information about them. Look too at the **MODELS** section for a list of (space-)time variogram and covariogram models that are are available. The `model()` function contains few examples for building spatial models using `modname` and `modpar`. For a detailed presentation about the way space(-time) (co)variogram models are encoded in the `modname`, `modpar` and `A` arguments in general, do refer to the [documentation](../doc/index.md) in Markdown format.
