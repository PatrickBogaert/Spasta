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

## Spatial prediction: Bayesian data fusion (example 7)

In this example, the user is invited to discover how multiple information sources can be merged using a Bayesian data fusion framework, without relying on the subsequent use of multivariate spatial prediction methods. For the sake of brevity, this is illustrated below with a simple case that involves a single secondary source of information, but the procedure is easily generalized to more complex situations.

### Loading data

[&uarr;](#top)
Let us load the [Virginia water](../datasets/index.md#virginia-water) dataset for the calcium (Ca) concentrations and for the pH values (that have already been processed in [example 6](./example6.md)):
```julia
julia> filepath=datasetpath("VirginiaWater_Ca.csv");
       (df,M1,head)=csv2cleandata(filepath); display(df);
       filepath=datasetpath("VirginiaWater_pH.csv");
       (df,M2,head)=csv2cleandata(filepath); display(df);
```
In parallel, let us load the polygon for the Virginia state border using the same projection:
```julia
julia> filepath=datasetpath("VirginiaPolygon.csv");
       (df,B,head)=csv2cleandata(filepath);
       border=B[:,1:2]; border=utm(border)/1000;
       xborder=border[:,1]; yborder=border[:,2];
```
Let us build the correponding array of coordinates `c1,c2` for Ca and pH, along with the corresponding vectors of mean values `z1,z2`, standard deviations `s1,s2` and coefficients of variation `cv1,cv2`:
```julia
julia> c1=M1[:,1:2]; z1=M1[:,5]; s1=M1[:,6]; cv1=s1./z1;  # variable 1 is Ca
       c2=M2[:,1:2]; z2=M2[:,5]; s2=M2[:,6]; cv2=s2./z2;  # variable 2 is pH
       c1=utm(c1)/1000; c2=utm(c2)/1000;                  # utm projection (in km)
       n1=length(z1); n2=length(z2); 
```
As seen from a spatial plot, Ca values are much less numerous than pH values. They exhibit a strong spatial clustering along few streams in the northwestern part of the state, where the river network is mainly aligned in the SO-NE direction as well:
```julia
julia> h=plot(); (width,height)=h[:size];   # get the default size of a plot

       kwargs=(aspect_ratio=:equal,         # set default attributes for the maps
       xlim=(250,1010),ylim=(4050,4400),
       xlabel="Easting [km]",ylabel="Northing [km]",
       size=[1.8*width,1.2*height],
       left_margin=5mm,bottom_margin=5mm);

       h=colorplot(c1,log.(z1 .+1);markersize=4,title="log(Ca+1)",kwargs...);
       h=polygonplot(xborder,yborder,h);
       display(h);
```
From now on, we will work with the logarithm of the Ca values:
```julia
julia> z1=log.(z1.+1);
       h=histogram(z1,xlabel="log(Ca+1)",ylabel="Count",legend=false);
       display(h);
```

### Measurements variability

[&uarr;](#top)
Values for Ca and pH are subject to variability through time, as specified by their corresponding standard deviations. For pH, this has already been investigated in [example 6](./example6.md). For Ca, the variability as measured by the coefficient of variation (CV) is much higher than for pH:
```julia
julia> h=histogram(cv1;xlabel="Coeff. of variation",ylabel="Count",legend=false);
       display(h);
```
Estimating the variogram for log(Ca+1) as well as the link between log(Ca+1) and pH values require however using data with limited uncertainty. Accordingly, we will use a subset of values with CV<10% for Ca and pH, but at the price of a strong reduction of the sample size for Ca:
```julia
julia> c1_low=c1[cv1.<0.1,:]; z1_low=z1[cv1.<0.1]; n1_low=length(z1_low);
       c2_low=c2[cv2.<0.1,:]; z2_low=z2[cv2.<0.1]; n2_low=length(z2_low);
       display(["Ca - initial sample size: n=$n1";
                "Ca - subset sample size:  n=$n1_low";
                "pH - initial sample size: n=$n2"; 
                "pH - subset sample size:  n=$n2_low"]);
```

### Conditional distributions

[&uarr;](#top)
For evidencing at best the conditional distribution of log(Ca)+1 given the observed pH value at the same location, we will use Ca and pH values that are collocated. For that goal, let us merge coordinates `c1,c2` and values `z1,z2` in a same array and vector, respectively. It is then easy to extract afterwards Ca and pH values that are jointly known (be patient, it takes a bit of time): 
```julia
julia> (c,z,idx)=noidx2idx(c1_low,z1_low,c2_low,z2_low); # merge coordinates and values
       (c_coll,Z_coll,idxnum)=czidx2coll(c,z,idx);       # extract collocated values
       z1_coll=Z_coll[:,1];                              # variable 1 is log(Ca+1)
       z2_coll=Z_coll[:,2];                              # variable 2 is pH
```
Using a local regression, it is possible to estimate a non parametric curve that provides E[log(Ca+1)|pH], i.e. the expected value of Ca given the observed value of pH at the same location, also known as the regression of log(Ca+1)|pH on pH:
```julia
julia> min_z2=min(z2...); max_z2=max(z2...); 
       dz2=(max_z2-min_z2)/100;
       z2_reg=collect(min_z2:dz2:max_z2);   # build a vector of pH values

       dmax=Inf; nmax=Inf; s=0.75; deg=1;   # estimate E[log(Ca+1|pH] 
       (Ez1_reg,_)=localregression(z2_reg,z2_coll,z1_coll,dmax,nmax,s,deg);
```
The conditional variance Var[log(Ca+1)|pH] is estimated from the regression residuals:
```julia
julia> T=[z2_reg Ez1_reg];                   # table of (pH,E[log(Ca+1)|pH)]) pairs
       res=z1_coll .- interp1D(z2_coll,T);   # interpolate E[log(Ca+1)|pH] at pH values
       varz1_reg=var(res);
```
Let us now draw the regression curve with its approximate 95% confidence bounds:
```julia
julia> h=scatter(z2_coll,z1_coll);
       plot!(h,z2_reg,Ez1_reg);
       plot!(h,z2_reg,Ez1_reg .+ 1.96*sqrt(varz1_reg);
             linestyle=:dash,linecolor=:teal);
       plot!(h,z2_reg,Ez1_reg .- 1.96*sqrt(varz1_reg);
            linestyle=:dash,linecolor=:teal);
       plot!(h;xlabel="pH",ylabel="log(Ca+1)",legend=false,
             title="Local regression");
       display(h);
```

### Variogram estimation

[&uarr;](#top)
As previously seen, Ca values suffers from a strong clustering effect and a preferential sampling along the SO-NE direction for locations in the northwestern part of the state. Let us illustrate the consequence of this by estimating the variogram with narrow distance classes and using the subset of log(Ca+1) values as previously selected:
```julia
julia> cl=collect(0:2:100); disp=true;
       (d,va,o,h)=variogram(c1_low,z1_low,cl;disp);
```
The parabolic behaviour for distances lower than 20 km is driven by the measurements that were mainly done along the same river segments in the northwestern area, as seen from the pairs of locations that are used to calculate this part of the variogram:
```julia
julia> dmin=0; dmax=20;
       (_,_,h2)=pairsplot(c1_low,dmin,dmax;title="Distances in (0,20] km",kwargs...);
       h2=polygonplot(xborder,yborder,h2);
       display(h2);
```
The log(Ca+1) values we have at hand cannot be considered as a representative sample over the state of Virginia. This prevents a sound estimation of the corresponding variogram. However, as log(Ca+1) and pH values are almost linearly related, a workaround is to use the pH variogram for modeling the spatial dependence of log(Ca+1) values, by substituting the sill of the pH variogram by the estimated variance of log(Ca+1):
```julia
julia> v1_low=var(z1_low);
       modnameV=["nugV","spherV"];
       modpar=[v1_low*(0.04/0.68),[v1_low*(0.64/0.68),30]]; 
       plot!(h,d,model(d,modnameV,modpar),linecolor=:red);
       display(h);
```
See [example 6](./example6.md) for the estimation and modeling of the variogram for pH.

### Spatial prediction using log(Ca+1) values

[&uarr;](#top)
So far we have been processing log(Ca+1) values instead of the original Ca values. As we know the variance of these Ca values, it is possible to get an estimate of the variance of the log(Ca+1) values using a linearization of the log(z+1) functional with respect to z, with d(log(z+1))/dz=(1/(z+1)). One thus obtain (details omitted here):

Var[log(Ca+1)] = (1/(Ca+1))^2 * Var[Ca]

where Var[Ca] values are the square of the standard deviations of the orignal Ca values. Using this formula, we thus obtain estimates for the variances `v1` of the log(Ca+1) values (we need to use the original `M1` array to get the values for doing this computation):
```julia
julia> VarCa=M1[:,6].^2; Ca=M1[:,5];
       v1=((1 ./ (Ca .+1 )).^2).*VarCa;
```
It is now possible to do a spatial predition of the log(Ca+1) values that account for the uncertainty of these values as measured by `v1`. Let us define the prediction grid with a node spacing of 4 km:
```julia
julia> x=collect(263:4:955); y=collect(4060:4:4388);
       (ck,X,Y)=grid2D(x,y);
       nx=length(x); ny=length(y);
```
The spatial prediction is then given with:
```julia
julia> modname=["nugC","spherC"];
       dmax=30; nmax=Inf; verb=true;
       (z1kME,v1kME)=krigingME(ck,c1,z1,v1,modname,modpar,dmax,nmax;verb);

       Z=reshape(z1kME,ny,nx);
       h=heatmap(x,y,Z;
                 title="krigingME for log(Ca+1)",
                 colorbar_title="mg/L",kwargs...);
       h=polygonplot(xborder,yborder,h;alphaout=1);
       display(h);
```
Without surprise, this map is rather smooth as the number of locations where log(Ca+1) measurements are at hand is limited. The short extent of the spatial correlation (up to 30 km) does not allow either to do meaningful predictions in some parts of the state.

### Spatial prediction using E[log(Ca+1)|pH] values

[&uarr;](#top)
As we have at hand additional information about the conditional distribution of log(Ca+1) as coming from the regression, we can use them to improve the predictions. It is easy to get the conditional means and variances of log(Ca+1) for the observed pH values: 
```julia
julia> z1_cond=interp1D(z2,T);       # conditional means E[log(Ca+1)|pH]
       v1_cond=ones(n2)*varz1_reg;   # conditional variances Var[log(Ca+1)|pH]
```
Assuming that these conditional distributions are Gaussian, we convert them to distributions of measurement errors:   
```julia
julia> meanz1=mean(z1_low);     # estimated mean of log(Ca+1)
       varz1=var(z1_low);       # estimated variance of log(Ca+1) (i.e. variogram sill)
       (me,ve)=BDF2ME(meanz1,varz1,z1_cond,v1_cond); # conversion to measurement error
```
It is worth remembering that there are locations where both log(Ca+1) and pH values are known. At these locations, we will discard the information brought by pH values, so that our results can directly be compared to those previously obtained when using only log(Ca+1) values:

```julia
julia> (idx1,idx2)=duplicate(c1,c2);  # idx2 refers to c2 locations that are also in c1
       idx=collect(1:n2);             # build a generic index for c2
       deleteat!(idx,idx2);           # delete idx2 from this generic index
       ce=c2[idx,:];                  # keep only c2 coordinates that are not in c1
       me=me[idx]; ve=ve[idx];        # keep only corresponding me,ve values
```

We can now do the spatial prediction by using together the information at locations where log(Ca+1) values are observed and at locations where only pH values are observed:
```julia
julia> dmax=30; nmax=25; verb=true;   # use at most the 25 closest locations
       c=[c1;ce]; z=[z1;me]; v=[v1;ve];
       (z1kME_BDF,v1kME_reg)=krigingME(ck,c,z,v,modname,modpar,dmax,nmax;verb);

       Z=reshape(z1kME_BDF,ny,nx);
       h=heatmap(x,y,Z;
                 title="krigingME for E[log(Ca+1)|pH]",
                 colorbar_title="mg/L",kwargs...);
       h=polygonplot(xborder,yborder,h;alphaout=1);
       display(h);
``` 

### Going further

[&uarr;](#top)
As initially mentioned, this example illustrates the use of a single secondary source of information for conducting the spatial prediction of a variable of interest using the `BDF2ME` and `krigingME()` function. The procedure can however be generalized when multiple secondary information sources are at hand. See, e.g., the `BMEgauss()` function for more information about this.