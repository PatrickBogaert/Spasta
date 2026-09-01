# Data : czidx2coll - extract the subset of collocated information for a set of variables

"""
    (csub,Zsub,idxnum)=czidx2coll(c,z,idx)

Extract the subset of collocated coordinates and values for a set 
of variables. 

See also the `coll2czidx()` function for the reverse operation that 
reshapes collocated information to a (c,z,idx) triplet.

If only separate pairs of (ci,zi)' coordinates and values are at hand 
for each variable, see the `noidx2idx()` function for merging them first. 
Duplicate coordinates for a same variable are not handled and generate 
an error. See, e.g., the `datamerge()` function for removing them first.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z : vector (n) -- sample values for nv variables at these locations
* idx : vector (n) -- positive integer values for indexing the nv variables in z
* csub : array (nsub,ndim) -- subset of collocated coordinates (with nsub<n)
* Zsub : array (nsub,nv) -- collocated values for the various variables
* idxnum : vector (nv) -- idx numbers for the columns in Zsub

The ith column in Zsub corresponds to the subset of values for the ith
variable that share the same coordinates with all other variables, and
(csub,Zsub[:,i]) are the corresponding pairs of coordinates and values.
Variables that are not collocated with any other variable will not appear
in the returned Zsub array.

Normally, idx contains contiguous integer values ranging from 1 to nv, that 
refer to the variable numbers. The case of possibly missing idx numbers is 
handled and generates a warning. See the `noidx2idx()` function for situations 
where missing numberss could happen.

In all cases, idxnum gives the correspondence between the columns of Zsub 
and the index numbers.

### Examples

* Let us first define two coordinates in 2D that will be collocated:
```julia-repl 
julia> c_coll=rand(2,2); display(c_coll);
```

* Build fictitious c,z,idx for 3 variables with c_coll included in c:
```julia-repl 
julia> c1=rand(4,2); c2=[c_coll;rand(2,2)]; c3=[rand(2,2);c_coll]; c=[c1;c2;c3];
       z=rand(12); u=Int.(ones(4)); idx=[u;2*u;3*u]; display([c z idx]);
```

* Extract now relevant information for c_coll locations (only in variables 2 and 3):
```julia-repl 
julia> (csub,Zsub,idxnum)=czidx2coll(c,z,idx); 
       display([csub Zsub]); display(idxnum);
```

### Dates & authors

* Modified April 15, 2026 -- Created April 06, 2026
* Patrick Bogaert

"""
function czidx2coll(c,z,idx)

    ### Do copies to avoid renaming variables

    c=copy(c)
    z=copy(z)
    idx=copy(idx)

    ### Do unit tests, get dimensions and set idxnum for return

    (c,z,idx,_,_)=UT_czidx("czidx2coll",c,z,idx,[])

    nv=unique(idx)      # get all existing variables numbers 
    nv=sort(nv)         # sort them in ascending order
    nvtot=length(nv)    # total number of existing variables
    idxnum=nv           # set idxnum content for return

    ### Check for contiguous variable numbers

    diffnv=diff(nv)

    if (min(nv...)!==1) || (max(diffnv...)!==1)
        @warn("czidx2coll : variable numbers from 1 to $(max(nv)) are not all present ; see idxnum.")
    end

    ### Check for duplicate coordinates on a per variable basis

    out=datacheck(c,z;idx,verb=false,lookfor="isdupli_cidx")
    idxdupli=[out.idx_isdupli_cidx[1];out.idx_isdupli_cidx[2]]
    if !isempty(idxdupli)
        @error("czidx2coll : some variables have duplicate coordinates ; this is not admitted.")
        return
    end
    
    ### Get the index of the lines to be deleted

    out=datacheck(c,z;idx,verb=false,lookfor="iscolloc")        # pairs of all collocated collocated coordinates
    idxcoll=unique([out.idx_iscolloc[1];out.idx_iscolloc[2]])   # unique line numbers of collocated coordinates

    ### keep only collocated line numbers and recheck for idx

    c=c[idxcoll,:]    
    z=z[idxcoll]
    idx=idx[idxcoll]

    nv=unique(idx)      # get all existing variable numbers 
    nv=sort(nv)         # sort them in ascending order
    nvtot=length(nv)    # total number of existing variables
    idxnum=nv           # set idxnum content for return

    ### Check if there is still something

    if isempty(c)
        csub=[]
        Zsub=[]
        idxnum=[]
        return csub,Zsub,idxnum
    end

    ### Get the subset of collocated coordinates (from first variable here)

    csub=c[idx.==nv[1],:]
    nsub=size(csub,1)

    ### Build the Z array

    Zsub=Array{Union{Float64,Int,Missing}}(undef,nsub,nvtot)
    Zsub[:,1]=z[idx.==nv[1]] 

    for i in 2:nvtot            # loop over the remaining variables
        ci=c[idx.==nv[i],:]
        zi=z[idx.==nv[i]]
        d=coord2dist(csub,ci)   # corresponding coordinates have a null distance
        for j in 1:nsub         # loop over lines of d and get right position for zi
            dj=d[j,:]
            idxj=findfirst(dj.==0)
            Zsub[j,i]=zi[idxj]
        end
    end

    ### Returns

    return csub,Zsub,idxnum
end