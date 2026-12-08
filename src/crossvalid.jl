# Prediction : crossvalid - leave-one-out cross-validation of predictions

"""
    (zcross,rmse)=crossvalid(funcname,args...;kwargs...)

Leave-one-out cross-validation (LOOCV) for the prediction methods.
Type `content();` and look at the **PREDICTION** section to see 
the implemented prediction methods.

### Arguments and returns

* funcname : function -- name of the prediction method to be used
* args : tuple (nargs) -- values of the nargs positional arguments for funcname
* kwargs : tuple (nkwargs) -- values of the nkwargs keyword arguments for funcname
* zcross : vector (n) -- results of the LOOCV at the n observed locations (with n>=3)
* rmse : scalar -- root mean square error for the predictions

Positional arguments are mandatory and must appear in the same order as
they are defined in funcname, while keywords arguments are optional and
can be provided in an arbitrary order, as when calling funcname.

For both positional and keyword arguments that relate to the prediction 
locations as defined in funcname (e.g., ck for all prediction methods), 
their content is not used, and they can simply be set as [].

If verb=true is specified in the keyword arguments, the count of the 
cross-validated values is displayed.

### Examples

* Let us first define some initial arguments (c,z) and parameters:
```julia-repl
julia> c=rand(10,2); z=randn(10); dmax=Inf; nmax=Inf; 
```

* For a LOOCV using `invdist()` with ck=[] and pow=2:
```julia-repl
julia> (zcross,rmse)=crossvalid(invdist,[],c,z,dmax,nmax,2;verb=true);
       display([z zcross]); display(rmse);
```

* Let us define few additional initial arguments:
```julia-repl
julia> Y=rand(10,2); deg=[1 0; 0 1]; s=1;
```

* For a LOOCV using `gwregression()` with ck=Yk=[]:
```julia-repl
julia> (zcross,rmse)=crossvalid(gwregression,[],c,z,[],Y,dmax,nmax,1,deg);
       display([z zcross]); display(rmse);
```

### Dates & authors

* Modified November 26, 2026 -- Created November 24, 2026
* Patrick Bogaert

"""
function crossvalid(funcname,args...;kwargs...)

    ### Check for the validity of funcname

    nameset=Set(["gwregression","invdist","kernelsmoothing","kriging",
                 "krigingME","localregression","nearestneigh"])
    stringfuncname=string(funcname)
        
    if !(stringfuncname in nameset)
        @error("crossvalid : $stringfuncname is not a valid function name.")
        return
    end

    ### Convert tuples to vectors for subsequent modifications

    args=[args[i] for i in 1:length(args)]
    kwargskeys=[keys(kwargs)[i] for i in 1:length(kwargs)]
    kwargsvalues=[values(kwargs)[i] for i in 1:length(kwargs)]   

    ### Get the value of the verb keyword argument 

    posverb=findall(kwargskeys.==:verb) # get position of verb
    if isempty(posverb)                                
        verb=false
    else
        posverb=posverb[1]              # convert vector to scalar
        verb=kwargsvalues[posverb]      # get the value for verb in keyword arguments
        kwargsvalues[posverb]=false     # set verb=false in keyword arguments
    end

    ### Get the number of locations and store corresponding information

    c=args[2]           # get location of known values
    z=args[3]           # get known values
    n=size(c,1)         # number of locations

    if n<3
        @error("crossvalid : number of observed locations must at least be equal to 3.")
        return
    end

    ### Special cases

    if stringfuncname=="gwregression"
        Y=args[5]
    end

    if (stringfuncname=="kriging") || (stringfuncname=="krigingME")
        posidx=findall(kwargskeys==:idx)                # get position of idx
        posidxk=findall(kwargskeys==:idxk)              # get position of idxk
        if !isempty(posidx) && !isempty(posidxk)
            idx=kwargsvalues[posidx]                    # get idx values
        end
    end

    if stringfuncname=="krigingME"
        v=args[4]
    end

    ### Main loop for cross-validation

    zcross=Vector{Union{Float64,Missing}}(undef,n)  # vector of cross-validated values

    for i in 1:n

        if verb==true 
            printcount(i,n;msg="crossvalid")    # display count if required
        end

        one2n=(1:n).!=i             # index of values not equal to i
        args[1]=reshape(c[i,:],1,:) # prediction at ith location
        args[2]=c[one2n,:]          # deletion of ith value from c
        args[3]=z[one2n]            # deletion of ith value from z

        ### Special cases

        if stringfuncname=="gwregression"   
            args[4]=reshape(Y[i,:],1,:) # set Yk to ith line of Y
            args[5]=Y[one2n,:]          # delete ith line of Y
        end

        if stringfuncname=="kriging" || stringfuncname=="krigingME"
            if !isempty(posidx)
                kwargsvalues[posidxk]=idx[i]        # set idxk to idx[i]
                kwargsvalues[posidx]=idx[one2n]     # delete ith value of idx
            end
        end

        if stringfuncname=="krigingME"
            args[4]=v[one2n]        # delete ith value oif v
        end

        ### Build the string for the positional arguments

        stringargs=""
        for i in 1:length(args)
            stringargs=stringargs * string(args[i]) * ","
        end

        ### Build the string for the keyword arguments

        if !isempty(kwargskeys)
            kwargs=(;zip(kwargskeys,kwargsvalues)...)   # rebuild the named tuple
            stringkwargs=string(kwargs)                 # convert tuple to string
            stringkwargs=stringkwargs[2:end-1]          # remove opening and closing parentheses
        else
            stringkwargs=""
        end

        ### Build the full string for the function call

        stringcall= stringfuncname * "(" * stringargs * stringkwargs * ")"

        ### evaluate the string for the function call

        out=eval(Meta.parse(stringcall)); 
        zcross[i]=out[1][1]

    end

    ### Compute root mean square error

    rmse=sqrt(sum((z-zcross).^2)/n)

    ### Return results

    return zcross,rmse

end