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

## Exploratory data analysis (example 1)

In this first example, the user is invited to get familiar with few functions for loading data file and for conducting exploratory data analysis using numerical and graphical tools.

### Loading data

[&uarr;](#top)
Let us first load the [Belgian temperature](../datasets/index.md#belgian-temperature) dataset:
```julia
julia> filepath=datasetpath("BelgianTemp.csv");
       (df,M,head)=csv2cleandata(filepath);
```
For the user's convenience, loaded data are both in a DataFrame format in `df` and in a matrix format in `M`, while `head` contains the name of the variables in each column of `M`. Let us display the content of `df`:
```julia
julia> display(df);
```
Let us extract the spatial coordinates in an array `c` (in km) and the corresponding altitudes and temperatures in vectors `alt` and `temp`, respectively:
```julia
julia> c=M[:,2:3]/1000; alt=M[:,4]; temp=M[:,5];
```

### Getting information about data

[&uarr;](#top)
We can get a summary of the most essential statistics separately for each variable:
```julia
julia> datastats(c,alt;verb=true);
       datastats(c,temp;verb=true);
```
However, it is useful to group `alt` and `temp` is a same vector `z` for a subsequent multivariate processing:
```julia
julia> (cz,z,idx)=noidx2idx(c,alt,c,temp);
```
where `cz` is now the coordinates for both `alt` and `temp` that are grouped in `z`, while `idx` is a vector of values equal to 1 for `alt` and equal to 2 for `temp`. A richer joint summary of the most essential statistics is now obtained with
```julia
julia> datastats(cz,z;idx,verb=true);
```
while specific information about coordinates `cz` and values `z` are now obtained with
```julia
julia> datacheck(cz,z;idx,verb=true);
```
Using either (`cz`,`z`,`idx`) or using separately (`c`,`alt`) and (`c`,`temp`), we can now explore futher our data using graphical tools.

### Vizualizing data

[&uarr;](#top)
Let us explore the spatial organization of `temp`. We will defining first some general information about our various figures:
```julia
julia> kwargs=(title="Temperature",aspect_ratio=:equal, 
               xlim=(510,800),ylim=(510,750),
               xlabel="Easting [km]",ylabel="Northing [km]");
```
Let us draw two figure using markers with a gradient color scheme and using bubbles:
```julia
julia> colorplot(c,temp;markersize=6,colorbar_title="°C",kwargs...);
       bubbleplot(c,temp;maxsize=10,kwargs...); 
```
We can also display the `temp` values on a map using a two-steps procedure:
```julia
julia> h=plot(;kwargs...);             # this creates first an empty plot
       valplot(c,temp;h,pointsize=6);  # this adds the temp values on it 
```
where `h` is a Plots object that can be modified afterwards if needed. Coming back now to the distribution of the `temp` values, their histogram is obtained with
```julia
julia> h=histogram(temp;xlabel="Temperature [°C]",legend=false);  # h is a Plots object
       display(h);   # this displays the object h
``` 
while the box-plot and the quantile-quantile plot are obtained with
```julia
julia> boxwhiskerplot(temp;ylabel="°C",title="Temperature");
       qqgaussplot(temp;xlabel="z quantile",ylabel="temp. quantile",title="Temperature");
```
Finally, as `alt` and `temp` are strongly correlated, it is worth using
```julia
julia> scatterplot(cz,z,idx;idxname=["Altitude [m]","Temperature [°C]"]);
```
for evidencing the negative linear relationship between `temp` and `alt`.

### Going further

[&uarr;](#top)
The main graphical functions have been illustrated above. See also `histscaled()` for density-scaled histograms. Other useful functions for data manipulations are available too. Use the regular `?` help in Julia REPL for accessing the documentation about `decluster()`, `utm()`, `boxcox()`, `yeojohnson()`, `coll2czidx()`, `czidx2coll()`, `datamerge()`, `datapurge()`, `duplicate()`.