# Sanitize : UT_czidx - unit testing for triplet of (coordinates,values,index)

"""
    (c,z,idx,n,ndim)=UT_czidx(funcname,c,z,idx,st)

Unit tests (UT) for sanitazing the format and the consistency of an array
of coordinates, a vector of values and an index of integer values (c,z,idx). 
Adequately formatted (c,z,idx) are returned, along with information about 
their dimensions.

This function is designed to be included in any function that uses 
(c,z,idx) as positional/keyword arguments. It handles all relevant tests 
for ensuring that c,z,idx have an identical first dimension and a valid
second dimension. It generates the relevant warning and error messages 
when needed by referring to the name of the caller function.

### Arguments and returns

* funcname : string -- name of the caller function
* c : array (n,ndim) -- coordinates at n locations
* z : vector (nz) -- sample values at locations c
* idx : vector (nidx) -- positive integer values for indexing variables at locations c
* st : boolean -- if true, last column of c are time instants.
* n : scalar -- first dimension of c,z,idx (with n=nz=nidx)
* ndim : scalar -- second dimension of c (with ndim>1 if st=true)

The funcname string is used for printing warning and error messages,
by including for the sake of clarity the name of the caller function, 
but it can be modified as wished as it is only used for that purpose.

If some of the (c,z,idx) arguments are not relevant, use c=[], z=[], idx=[], st=[] 
and they will be processed accordingly. If some of the returns are not relevant, use
the bare underscore notation (i.e., "_") at the position of the corresponding
returns.

### Examples

* The `datastats()` function checks and possibly fixes the (c,z,idx) arguments 
  with the following call : (c,z,idx,n,ndim)=UT_czidx("datastats",c,z,idx,st).

### Dates & authors

* Modified March 29, 2026 -- Created March 28, 2026
* Patrick Bogaert

"""
function UT_czidx(funcname,c,z,idx,st)

    ### Initialize dimensions

    n=0
    ndim=0
    ntemp=Vector{Int}(undef,0)  # for storing various first dimensions

    ### Initialize st if st=[]

    if isempty(st)
        st=false
    end
    
    ### Check for c,z,idx 

    (c,nc,ndim)=UT_c(funcname,c,st)
    (z,nz)=UT_z(funcname,z)
    (idx,nidx)=UT_idx(funcname,idx)
    
    ### Push in ntemp if is not missing

    if !iszero(nc)   push!(ntemp,nc)   end
    if !iszero(nz)   push!(ntemp,nz)   end
    if !iszero(nidx) push!(ntemp,nidx) end

    ### Check for compatible dimensions

    ntemp=unique(ntemp)
    if length(ntemp)==1
        n=ntemp[1]          # n must be a scalar
    else
        if ismissing(idx)      
            @error("$funcname : first dimension of coordinates and values must be identical.")
            return
        elseif !isempty(idx)  
            @error("$funcname : first dimension of coordinates, values and index must be identical.")
            return
        end
    end

    ### Returns

    return c,z,idx,n,ndim
end
