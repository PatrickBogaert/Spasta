# Data : datamerge - merge values at duplicate locations in a data set

"""
    (cnew,znew,idxnew)=datamerge(c,z;idx=missing,f=mean)

Merge values at duplicate locations for a (set of) sample(s) so that
each location is unique and is associated with a single value.

Prior to using this function, it is highly recommended to purge the data
from all contagious and non-processable values among {NaN,Inf,missing,nothing}
(see the `datapurge()` function for that goal). See also the `datacheck()` and 
`datastats()` functions for a detailed diagnostic about the content of the sample(s).

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations
* z : vector (n) -- sample values at the c locations
* cnew : array (k,ndim) -- coordinates after merging z (with k<=n)
* znew : vector (k) -- sample values after merging z
* idxnew : vector (k) -- index after merging z (only if idx is specified)

### Optional arguments

* idx : vector (n) -- positive integer values for indexing variables in z (default value is missing)
* f : function -- applied on the sets of z values to be merged. Classical choices are :
  * f=z->mean(z) : replace each set of values by its arithmetic average
  * f=z->min(z...) : replace each set of values by its minimum
  * f=z->max(z...) : replace each set of values by its maximum
  * f=z->median(z) : replace each set of values by its median
  Any other user-designed function can be used, as long as it returns 
  a number and accepts both a number and a numerical vector as argument.

### Examples

* For keeping only the maximum value at identical locations when there is no idx:
```julia-repl
julia> c=[1 0; 1 1; 0 1; 1 1;1 1]; z=[4,6,3,2,5]; 
       f=z -> max(z...); (cnew,znew)=datamerge(c,z;f);
       display([c z]); display([cnew znew]);
```

* Doing the same now when there is an idx:
```julia-repl
julia> idx=[1;1;2;3;3]; (cnew,znew,idxnew)=datamerge(c,z;idx,f);
       display([c z idx]); display([cnew znew idxnew]);
```

* As a side effect, for space-time data with time instants in the last colmumn 
  of c, `datamerge(c[:,1:end-1],z;idx,f=mean)` yields mean values of z in space 
  at locations having at least two measurements in time, while 
  `datamerge(c[:,end],z;idx,f=mean)` yields mean values of z in 
  time at time instants having at least two measurements in space.

### Dates & authors

* Modified April 15, 2026 -- Created March 26, 2026
* Patrick Bogaert

"""
function datamerge(c,z;idx=missing,f=mean)

    ### Do unit tests and get dimensions

    (c,z,idx,n,ndim)=UT_czidx("datamerge",c,z,idx,[])

    ### Get the index of the locations where duplicates occur

    if ismissing(idx)
        out=datacheck(c,z,verb=false,lookfor="isdupli_c")           # get index for univariate case
        idxout1=out.idx_isdupli_c[1]
        idxout2=out.idx_isdupli_c[2]
    else
        out=datacheck(c,z;idx,verb=false,lookfor="isdupli_cidx")    # get index for multivariate case
        idxout1=out.idx_isdupli_cidx[1]
        idxout2=out.idx_isdupli_cidx[2]
    end          

    ### Build a unique index for locations where duplicates occur

    idxdupli=unique([idxout1;idxout2])  # get the index of all locations involved in a duplicate
    idxduplitemp=copy(idxdupli)         # copy for while loop
    ndupli=length(idxdupli)             # count the number of locations

    ### Keep a simple instance for each duplicate location 

    idxnomoredupli=Vector{Any}(undef,0) # vector for storing index of locations
    zstore=Vector{Any}(undef,0)         # vector for storing f() values
    if !ismissing(idx)
        idxstore=Vector{Any}(undef,0)   # vector for storing idx values
    end

    while ndupli>0                      # iterate as long as there are duplicates

        idxfirst=idxduplitemp[1]        # pick up first value of the index
        c1=c[idxfirst,:]                # extract location at first value of index 
        c1=reshape(c1,1,ndim)           # force a line vector format
        c2=c[idxduplitemp[2:end],:]     # extract all other coordinates

        if ismissing(idx)
            d=vec(coord2dist(c1,c2))                # compute vector of distances without idx
        else
            idx1=idx[idxfirst]                      # extract idx at first value of index 
            idx2=idx[idxduplitemp[2:end]]           # extract all other idx
            d=vec(coord2dist([c1 idx1],[c2 idx2]))  # compute vector of distances accounting for idx
        end
        isd0=Bool.([1;iszero.(d)])      # boolean is 1 if distance is null (including id0[1]=1 for c1)
        posd0=findall(iszero.(d)).+1    # get position of null
        idxidem=idxduplitemp[posd0]     # get index of other locations at identical coordinates

        fz=f([z[idxfirst];z[idxidem]])  # apply the function f() on all relevant z values

        push!(idxnomoredupli,idxfirst)  # update index of locations      
        push!(zstore,fz)                # add processed f() values
        if !ismissing(idx)
            push!(idxstore,idx1)   # add index if present
        end

        idxduplitemp=idxduplitemp[.!isd0]   # update index by deleting all processed locations
        ndupli=length(idxduplitemp)         # update length of index

    end

    ### Keep only non duplicate locations 

    one2n=collect(1:n)    
    one2n[idxdupli].=0         # keep only non duplicate locations
    cnew=c[one2n.!=0,:]        # keep only non duplicate locations
    znew=z[one2n.!=0]          # keep corresponding z values

    if !ismissing(idx)
        idxnew=idx[one2n.!=0]  # corresponding index values
    end

    ### Add stored information about merge duplicates

    cstore=c[idxnomoredupli,:]  # extract the store coordinates with no more duplicates
    cnew=[cnew;cstore]          # add merged locations without duplicates
    znew=[znew;zstore]          # add f(.)-processed values for duplicates

    if !ismissing(idx)
        idxnew=[idxnew;idxstore]  # add corresponding index values
    end

    ### Returns

    if ismissing(idx)
        return cnew,znew
    else
        return cnew,znew,idxnew
    end

end
