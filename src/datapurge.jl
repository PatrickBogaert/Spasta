# Utilities : datapurge - purge a data set from contagious and non-processable values

"""
    (cnew,znew,idxnew)=datapurge(c,z;idx=missing,del="all")

Purge a (set of) sample(s) from all contagious and non-processable values 
among the set {NaN,Inf,missing,nothing}. Prior to using this function, see 
the `datacheck` and `datastats` functions for a detailed diagnostic about 
the content of the sample(s).

Note that elements in z with a type equal to Nothing are automatically deleted 
by this function whatever the choice made for the del string (see below).

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations
* z : vector (n) -- sample values at the c locations
* cnew : array (k,ndim) -- coordinates after purging z (with k<=n)
* znew : vector (k) -- sample values after purging z
* idxnew : vector (k) -- index after purging z (only if idx is specified)

### Optional arguments

* idx : vector (n) -- positive integer values for indexing variables in z (default value is missing)
* del : string -- specify which z values will be deleted. Possible strings are :
  * "all" : all the properties below, when feasible (default value)
  * "isnothing" : values such that isnothing(z[i])=true
  * "ismissing" : values such that ismissing(z[i])=true
  * "isnan" : values such that isnan(z[i])=true 
  * "isinf" : values such that isinf(z[i])=true

### Examples

* When removing only NaN's :

```julia-repl
julia> c=[1 0; 1 1; 0 1; 1 1;1 1]; z=[4;NaN;3;Inf;5]; (cnew,znew)=datapurge(c,z,del="isnan")
       display([c z]); display([cnew znew]);
```

* When removing all contagious and non-processable values :

```julia-repl
julia> (cnew,znew)=datapurge(c,z,del="all")
       display([c z]); display([cnew znew]);
```

### Dates & authors

* Modified April 15, 2026 -- Created March 26, 2026
* Patrick Bogaert

"""
function datapurge(c,z;idx=missing,del="all")

    ### Do unit tests and get dimensions

    (c,nc,_)=UT_c("datapurge",c,[])
    (z,nz)=UT_z("datapurge",z)
    (idx,_)=UT_idx("datapurge",idx)

    ### Purge data for nothing first and for other choices of {missing, NaN, Inf} afterwards

    one2n=collect(1:nz)
    ztemp=copy(z)

    ispurged=isnothing.(ztemp)              # force a purge for the nothing values
    one2n=one2n[.!ispurged]
    ztemp=ztemp[.!ispurged]

    if del=="all" || del=="ismissing"
        ispurged=ismissing.(ztemp)
        one2n=one2n[.!ispurged]
        ztemp=ztemp[.!ispurged]
    end

    if del=="all" || del=="isnan"
        ispurged=isnan.(ztemp)
        ispurged[ismissing.(ispurged)].=0   # replace possible missing values with 0's
        one2n=one2n[.!ispurged]
        ztemp=ztemp[.!ispurged]
    end

    if del=="all" || del=="isinf"
        ispurged=isinf.(ztemp)
        ispurged[ismissing.(ispurged)].=0   # replace possible missing values with 0's
        one2n=one2n[.!ispurged]
        ztemp=ztemp[.!ispurged]
    end

    znew=z[one2n]

    if !iszero(nc) 
        cnew=c[one2n,:]
    end

    if !ismissing(idx)          # nested "if" required as isempty(missing) generates an error
        if !isempty(idx)
            idxnew=idx[one2n]
        else
            idxnew=[]
        end
    end

    if ismissing(idx)
        return cnew,znew
    else
        return cnew,znew,idxnew
    end

end

