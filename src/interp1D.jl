# Numerical : interp1D - interpolate linearly from a 1D lookup table

""" 
    y=interp1D(x,T;sorted=true)

Linear interpolation from a 1D lookup table T.

### Arguments and returns

* x : scalar/vector/array -- values for which y=f(x) are sought
* T : array (n,2) -- array where each line is a pair of values (x,f(x))
* y : scalar/vector/array -- linearly interpolated value at x

The function operates on scalar, vector and array inputs of any dimensions 
for x and returns y of same dimensions.

### Optional arguments

* sorted : boolean -- true if the table is sorted in ascending order with respect to its 
  first column (default value is true).

### Examples

* Interpolate the values of y=sin(x) at x=pi/6 from a prebuild lookup table T:
```julia-repl
julia> xT=(0:pi/20:2*pi); T=[xT sin.(xT)]; 
       y=interp1D(pi/6,T); display(h);
```

* If needed and prior to the call, use T[sortperm(T[:,1]),:] for sorting 
  the table based on its first column.

### Dates & authors

* Modified April 21, 2026 -- Created February 11, 2026
* Patrick Bogaert

""" 
function interp1D(x,T;sorted=true)

    x=Float64.(x)       # convert to Float type
    T=Float64.(T)       # convert to Float type

    if isa(x,Number)    # convert to an array if x is scalar
        x=[x]
        flag=1          # keep track of the conversion
    else
        flag=0
    end

    if sorted==false
        Tsort=T[sortperm(T[:,1]),:]     # sort with respect to first column
        xT=Tsort[:,1]   # extract vector of x coordinates
        yT=Tsort[:,2]   # extract vector of y coordinates
    else
        xT=T[:,1]   # extract vector of x coordinates
        yT=T[:,2]   # extract vector of y coordinates
    end

    y=copy(x)       # make a copy of x for setting dimensions of y

    for k in eachindex(x)   # iterate over x using single indexing

        #---- Check for input issues

        if x[k]<xT[1]
            @error("interp1D : value below mininum at hand in lookup table.")
            return
        end
        if x[k]>xT[end]
            @error("interp1D : value above maximum at hand in lookup table.")
            return
        end

        #---- Interpolate

        i=findlast(xT.<=x[k])   # find index of closest left value
        j=findfirst(xT.>=x[k])  # find index of closest right value
    
        if i!==j
            w=(x[k]-xT[i])/(xT[j]-xT[i]) # compute weight as fraction of interval
            y[k]=(1-w)*yT[i]+w*yT[j]     # weighted sum of left and right values
        else
            y[k]=yT[i]
        end

    end

    ### Convert back to scalar if flag==1

    if flag==1
        y=y[1];
    end
  
    return y
end
