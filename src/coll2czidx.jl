# Utilities : coll2czidx - reshape collocated information to triplet

"""
    (cvec,zvec,idx)=coll2czidx(c,Z)

Reshape collocated information to a (c,z,idx) triplet. 

See also the `czidx2coll` function for the reverse operation that 
reshapes the (c,z,idx) triplet to collocated information.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* Z : array (n,nv) -- sample values for nv variables at these locations
* cvec : array (n*nv,ndim) -- repeated coordinates at n locations 
* zvec = vector(n*nv) -- vertical stacking of the columns in Z
* idx : vector (n*nv) -- positive integer values for indexing the nv variables in z

The ith column in Z corresponds to the values for the ith variable, and 
idx contains contiguous integer values ranging from 1 to nv that 
refer to the columns of Z. 

### Examples

* Reshape collocated information at three 2D locations for two variables :
```julia-repl 
julia> c=rand(3,2); Z=randn(3,2); (cvec,zvec,idx)=coll2czidx(c,Z);
       display([c Z]); display([cvec zvec idx]);
```

### Dates & authors

* Modified April 16, 2026 -- Created April 16, 2026
* Patrick Bogaert

"""
function coll2czidx(c,Z)

    ### Do unit tests and get dimensions

    (c,n,ndim)=UT_c("coll2czidx",c,[])
    nz=size(Z,1)

    if nz!==n
        @error("coll2czidx : coordinates and values must have the same first dimension.")
        return
    end

    if isa(Z,Vector)
        @warn("coll2czidx : Z is a vector while an array is expected.")
        Z=Z[:,:]
        nv=1
    else
        nv=size(Z,2)
    end

    ### Stack c and z vertically and create idx

   cvec=Array{Union{Int,Float64}}(undef,0,ndim)
   zvec=Vector{Union{Int,Float64,Missing}}(undef,0)
   idx=Vector{Int}(undef,0)

    for i in 1:nv
        cvec=[cvec;c]
        zvec=[zvec;Z[:,i]]
        idx=[idx;Int.(i*ones(n))]
    end
    
    ### Returns

    return cvec,zvec,idx
end