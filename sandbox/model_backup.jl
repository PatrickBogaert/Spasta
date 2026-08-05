# Models : model - (co)variogram values for spatial pairs of points

""" 
    vaco=model(d,modname,modpar;parvec=false)

Compute the value of the (co)variogram for pairs of points that 
are separated by a given distance in space using the definition of 
a (possibly nested) (co)variogram model.

### Arguments and returns

* d : scalar/vector/array -- distances for which (co)variogram values are sought
* modname : vector (k) -- strings with the name(s) of the (co)variogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* vaco : scalar/vector/array -- (co)variogram values at distances d

The function operates on scalar, vector and array of any dimensions 
for d and will return vaco of same dimensions.

### Optional arguments

* parvec : boolean -- true if all parameters are stored in a single vector (default is false)

For nested (co)variogram models, the various names and parameters should 
be specified as Vectors in a Vector (see examples below). For a list of all available 
(co)variogram models, type `content();` and look for the MODELS section
in the list.

For specific needs, it is also useful to define modpar as a single vector that contains 
all the parameters of the various models; try collect(Iterators.flatten(modpar))
to see the result of this conversion. When parvec=true, this definition of modpar will 
be used and the conversion of the modpar argument will automatically be made accordingly.

### Examples

* Let us first define a vector of distances :

```julia-repl
julia> d=collect(0:0.05:1);
```

* Values for the nugget effect covariogram model with a variance equal to 1 :

```julia-repl
julia> co=model(d,["nugC"],[1]); using Plots; plot(d,co);
```

* Same as above ; for a single model, a simplified syntax is accepted :

```julia-repl
julia> co=model(d,"nugC",1); using Plots; plot(d,co);
```

* Values for the spherical variogram model with parameters (1,1) :

```julia-repl
julia> va=model(d,"spherV",[1,0.5]); using Plots; plot(d,va);
```

* Value for nested nugget effect and exponential covariogram models :

```julia-repl
julia> co=model(d,["nugC","expoC"],[1,[2,0.5]]); using Plots; plot(d,co);
```

* Same as above with a single vector of parameters :

```julia-repl
julia> co=model(d,["nugC","expoC"],[1,2,0.5];parvec=true);
```

### Dates & authors

* Modified April 23, 2026 -- Created February 27, 2026
* Patrick Bogaert

""" 
function model(d,modname,modpar;parvec=false)
     
    ### Check for input issues

    if min(d...)<0
        @error("model : distances cannot be negative")
        return
    end

    ### Get dimensions and fix types

    vaco=copy(d)        # set as same dimensions as d
    vaco=vaco*0         # set all initial values to 0

    if isa(modname,String)==true    # if there is a single model
        modname=[modname]           # embed String in a Vector
        modpar=[modpar]             # embed parameters in a Vector
    end
        
    nmod=length(modname)    # get number of models

    ### Add the various models

    if parvec==true     #--- case vecpar=true 

        modparvec=collect(Iterators.flatten(modpar))    # flatten modpar as single vector
        count=1  
        for i in 1:nmod                             # loop over the models
            fsymb=Symbol(modname[i])                    # get name of the model as Symbol
            fname=getfield(Main,fsymb)                  # get name of the model as callable function
            npar=first(methods(fname)).nargs -2         # get number of model parameters (beyond input d)
            modpari=modparvec[count:count+npar-1]       # extract parameters
            vacoi=getfield(Main,fsymb)(d,modpari...)    # evaluate ith model at distance d
            vaco=vaco+vacoi                          # sum with the previous models
            count=count+npar
        end
    else                #--- case vecpar=false 
    
        for i in 1:nmod                             # loop over the models
            f=Symbol(modname[i]);                       # get name of the model as Symbol
            vacoi=getfield(Main,f)(d,modpar[i]...)      # evaluate ith model at distance d
            vaco=vaco+vacoi                             # sum with the previous models    
        end
    end

    return vaco
end
