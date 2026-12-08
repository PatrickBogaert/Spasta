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

## Spatial prediction: Gaussian transformation (example 8)

In this example, the user is invited to get familiar with the idea of transformating data. The goal is to make them closer to Gaussian distributed values, with the aim of improving the quality of the predictions. Indeed, if data are assumed to be jointly Gaussian distributed, a best linear predictor like kriging becomes the best possible predictor in the mean square sense (i.e. there is no better predictor for minimizing the prediction variance). The classical approach is to apply first a monotone function to the data, prior to the modeling and prediction steps that were already illustrated in [example 3](./example3.md) and [example 4](./example4.md).

### Improving data vizualization

[&uarr;](#top)
Let us load the [Swiss Jura](../datasets/index.md#swiss-jura) dataset by focusing on lead concentrations:
```julia
julia> filepath=datasetpath("SwissJura.csv");
       (df,M,head)=csv2cleandata(filepath);
       display(df);
       c=M[:,1:2]; y=M[:,7];    # get coordinates and concentrations for lead
```

An overview of the spatial distribution of these concentrations is obtained with
```julia
julia> kwargs=(aspect_ratio=:equal,
               xlim=(0.3,5.1),ylim=(0.3,5.9),
               xlabel="Easting [km]",ylabel="Northing [km]",
               colorbar_title="ppm",
               size=(600,600)
               );    
       h=colorplot(c,y;markersize=6,legend=false,title="Lead",kwargs...);
       display(h);
```

Unfortunately, the spatial pattern is not clearly evidenced. This is due to few high values, as seen from the histogram:
```julia
julia> h=histogram(y;xlabel="Lead [ppm]",ylabel="Counts",legend=false);  
       display(h); 
```

A simple fix is to transform the concentrations, eg., using the natural logarithm of concentrations instead:
```julia
julia> z=log.(y); 
       h1=histogram(z;xlabel="log(Lead)",ylabel="Counts",legend=false);  
       h2=colorplot(c,z;markersize=6,legend=false,title="log(Lead)",kwargs...);
       display(h1); display(h2);
```

The Box-Cox and Yeo-Johnson transformations are popular choices (see `boxcox()` and `yeojohnson()`). They can be optimized to make the sample distribution as close as possible to a Gaussian distribution, e.g., by minimizing the sample skewness as given by `bowleygalton()`. This can be done using a simple solver as `funcsolve()`: 
```julia
julia> f=(pow,y)->bowleygalton(yeojohnson(y,pow));     # skewness of the transformation
       a=-5; b=1;                                      # interval [a,b] for pow values
       powest=funcsolve(f,a,b,y); display(powest);     # powest makes skewness equal to 0
       z=yeojohnson(y,powest);                         # apply optimized transformation
       h=histogram(z;xlabel="Yeo-Johnson(Lead)",ylabel="Counts",legend=false);  
       display(h);
```

One can see that the logarithmic and Yeo-Johnson transformations are close to each other in our case:
```julia
julia> h=scatter(y,z,label="Yeo-Johnson");
       ysort=sort(y); 
       plot!(h,ysort,log.(ysort);label="log");
       plot!(h;xlabel="y [ppm]",ylabel="z");
       display(h);
```

### Doing modeling and prediction using transformed data

[&uarr;](#top)
From now on, all estimation, modeling and prediction steps are making use of the transformed data. This is done in a similar way as for the stationary case of [example 3](./example3.md) and the univariate case of [example 4](./example4.md), that include (i) the variogram estimation, (ii) the variogram modeling, and (iii) the spatial prediction using ordinary kriging:

#### (i) Variogram estimation

```julia
julia> cl=collect(0:0.1:2); disp=true;                         
       (d,va,o,h)=variogram(c,z,cl;disp);
```

#### (ii) Variogram modeling

```julia
julia> modname=["nugV","spherV","spherV"];
       modpari=[0.05,[0.1 0.3],[0.05 2]];      
       (modpar,h2)=modelfit(d,va,o,modname,modpari;h);           
```

#### (iii) Kriging prediction

```julia
julia> xgrid=collect(0.3:0.05:5.1); ygrid=collect(0.3:0.05:5.9);
       (ck,X,Y)=grid2D(xgrid,ygrid);                   
       nx=length(xgrid); ny=length(ygrid);

       dmax=Inf; nmax=15; poly=0; verb=true
       (zk,vk)=kriging(ck,c,z,modname,modpar,dmax,nmax;poly,verb);    

       Zk=reshape(zk,ny,nx); Vk=reshape(vk,ny,nx);
       ishighvar=(vk.>0.7*max(vk...)); 
       zk[ishighvar].=NaN; vk[ishighvar].=NaN;              
       h1=heatmap(xgrid,ygrid,Zk;title="Predicted values",kwargs...)
       h2=heatmap(xgrid,ygrid,Vk;title="Prediction variances",kwargs...,)
       display(h1);display(h2);
```

### Relating results to the original scale

[&uarr;](#top)
Even if using transformed values is beneficial, the questions to be answered are formulated about the original values. E.g. let us assume that we are interested by mapping the probability that lead concentrations (Y) exceed a maximum admissible value of 100 ppm. As we have P(Y>100)=P(g(Y)>g(100)) for a monotone function g(.), with g(Y)=Z in our case, we can compute the equivalent maximum admissible value on the Z scale:
```julia
julia> ymax=100;                        # Maximum admissible value for Y
       zmax=yeojohnson(ymax,powest);    # this is Z=g(Y) for Y=ymax
       zmax=zmax[1];                    # convert the vector of size 1 to a scalar
       display(zmax); 
```

It is now easy to compute P(g(Y)>g(100)) if we assume that Z=g(Y) is Gaussian distributed, as kriging predicted values and prediction variances are then the mean and the variance of these Gaussian distributions, respectively:
```julia
julia> pk=[]; nk=length(zk)
       for i in 1:nk
           pki=1-gausscdf(zmax,m=zk[i],v=vk[i]);
           push!(pk,pki);
       end
```

We can now draw the corresponding map for the probability of exceeding a concentration of 100 ppm:
```julia
julia> Pk=reshape(pk,ny,nx); 
       h3=heatmap(xgrid,ygrid,Pk;title="Probability of exceedance",kwargs...);
       display(h3);
```

It is worth mentioning that even if the distribution is Gaussian on the Z scale, this is not true in general on the Y scale. Let us illustrate this for one of the prediction location:

```julia
julia> f=x->yeojohnsoninv(x,powest);    # inverse transform from Z to Y
       i=3000;                          # arbitrary selection of a location
       display([zk[i] vk[i]]);          # predicted value and prediction variance

       out=gausstransform(f,zk[i],vk[i]); # transform of the Gaussian

       kwargs1=(xlabel="z values", ylabel="Density",legend=:none);
       h1=plot(out.z,gausspdf.(out.z;m=zk[i],v=vk[i]);kwargs1...); # 1st subplot
       kwargs2=(xlabel="y values", ylabel="Density",legend=:none);
       h2=plot(out.y,out.fy;kwargs2...);                           # 2nd subplot
       l=@layout [a b]                                             
       h=plot(h1,h2;layout=l,size=(900,400),margin=5mm)            # both plots
       display(h)
```

Finally, it is worth emphasizing that one cannot simply convert predicted values `zk` on the transformed (Z) scale to predicted values `yk` on the original (Y) scale by applying the inverse transform `f(zk)`. Indeed, this leads to biased predicted values:

```julia
julia> yki=yeojohnsoninv(zk[i],powest);        # using the inverse transform
       scatter!(h2,[yki],[0];color=:red);      # wrongly predicted value 
       scatter!(h2,[out.my],[0];color=:blue);  # correctly predicted value
       display(h2);display([yki out.my]);
```

### Going further

[&uarr;](#top) 
Beside the power transform family (that includes Box-Cox and Yeo-Johson transforms), any monotone (and thus invertible) function can be used. E.g., one could consider a Gaussian anamorphosis using a kernel-based estimate of the density obtained from the sample. However, even is such transforms ensure that values are marginally Gaussian distributed, there is no guarantee that their joint distribution is Gaussian. For that goal, truly nonlinear approaches need to be considered.