# Models : modelfit - parameter estimation of a spatial (cross-)(co)variogram model

"""
    (modpar0,hnew)=modelfit(d,vaco,o,modname,modpari;w=missing,r=0.2,tol=1e-6,nit=200,verb=false,h=missing)

Estimate the parameters of a (possibly nested) (cross-)(co)variogram model
using an iterative weighted least squares procedure based on the method-of-moments 
estimate obtained from the `(cross)(co)variogram()` functions.

### Arguments and returns

* d : vector (nc) -- mean distance in the nc intervals
* vaco : vector (nc) -- estimated (cross-)(co)variogram values
* o : vector (nc) -- number of pairs in the nc intervals
* modname : vector (k) -- strings with the name(s) of the model(s)
* modpari : vector (k) -- initial guesses for the model(s) parameters
* modpar0 : vector (k) -- vectors of estimated parameters values 
* hnew : object -- new handle to the plot for subsequent use (only if h is not missing)

See the `(cross)(co)variogram(1D)()` functions for details about the 
estimation of the (cross-)(co)variogram and the corresponding parameters d,vaco,o. 

See the `model()` function for details about the (cross-)(co)variogram model names 
and parameters encoding in modname and modpar. 

### Optional arguments

* w : vector (nc) -- weights for the intervals (default value is missing)
* r : scalar -- initial scaling factor for the search pattern (default value is 0.2)
* tol : scalar -- maximum admissible estimation error for the parameters (default value is 1e-6)
* nit : scalar -- maximum number of iterations before stopping the search algorithm (default value is 200)
* verb : boolean -- verbose mode; if true, print the results at each iteration (default value is false)
* disp : boolean -- true for drawing the estimated model (default value is false)
* h : object -- handle to the plot coming from the `(cross)(co)variogram()` function (default value is missing)

The weights w must all be positive and finite. Classical choices are :
    
* w=ones(nc) : weights are all equal
* w=o : weights are proportional to the number of pairs
* w=o./d : weights are linearly decreasing with the distance as well (default choice when w=missing)

See also the `funcmultmin()` function for details about the default direct search algorithm 
and the corresponding optional parameters (r,tol).

### Examples

* Let us create a fictitious method-of-moments estimate:
```julia-repl
julia> c=rand(100,2); modname=["nugC","spherC"]; modpar=[1,[2,0.5]];
       z=simuchol(c,modname,modpar); cl=collect(0:0.05:1); 
       (d,va,o,h)=variogram(c,z,cl,disp=true);
```

* Let us now estimate the parameters of the corresponding model:
```julia-repl
julia> (modpar0,h)=modelfit(d,va,o,["nugV","spherV"],[1,[2 0.5]];h);
       display(modpar0);
```

### Dates & authors

* Modified June 16, 2026 -- Created March 04, 2026
* Patrick Bogaert

"""
function modelfit(d,vaco,o,modname,modpari;w=missing,r=0.2,tol=1e-6,nit=200,verb=false,h=missing)

    ### Do unit tests

    (modname,modpari,_,nmod)=UT_modA("modelfit",modname,modpari,[])

    ### Keep track of the parameters organization and flatten modpari

    idx=Vector{Int}(undef,nmod)
    for i in 1:nmod
        idx[i]=length(modpari[i])
    end
    modparveci=collect(Iterators.flatten(modpari))

    ### Check if there are at least two parameters

    if length(modparveci)==1
        @error("modelfit : at least two parameters should be involved.")
        return
    end

    ### Define defaults weights and check for covariogram case when w=o./d

    if ismissing(w)
        w=o./d
    end

    if isinf(w[1]) && isequal(d[1],0)    d[1]==0
        w[1]=w[2]
    end

    ### Define the objective function f and do the optimization

    w=w/sum(w)      # normalize weights so they sum to 1
    parvec=true     # use flattened vector of parameters in the model function

    function f(x,w,d,modname,vaco;parvec)
        out=sum((w.*(model(d,modname,x;parvec)-vaco)).^2)  # quadratic loss function
        return out
    end

    ### Do the optimization
    
    parvecoptim=funcmultmin(f,modparveci,w,d,modname,vaco;r,tol,nit,verb,parvec)

    ### Display result if requested

    if !ismissing(h)

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        hnew=deepcopy(h)            # copy figure h to figure hnew
        maxd=max(d...)
        dd=dd=[0;eps();eps():maxd/50:1.1*maxd]; # vector of distances for plot

        scatter(hnew,d,vaco,
        xlimits=(-0.01*maxd,1.1*maxd),
        markercolor=:blue,
        legend=false,
        xlabel = "Distance",
        ylabel = "(Cross-)(co)variogram",
        frame=:origin
        )
        plot!(hnew,dd,model(dd,modname,parvecoptim;parvec),linecolor=:red)

        display(hnew)
        backend(backend_init)       # change backend to initial one
    end

    ### Reformat back according to parameters organization

    modpar0=[]
    count=1
    for i in 1:nmod
        imod=parvecoptim[count:count+idx[i]-1]
        if idx[i]==1
            push!(modpar0,imod[1])
        else
            push!(modpar0,imod)
        end
        count=count+idx[i]
    end

    ### Return outputs

    if ismissing(h)
        return modpar0
    else
        return modpar0,hnew
    end
end
