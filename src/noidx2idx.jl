# Utilities : noidx2idx - stack vertically arrays/vectors of coordinates/values

"""
    (c,z,idx)=noidx2idx(c1,z1,c2,z2,more...)

Stack vertically an arbitrary number of arrays of coordinates and vectors 
of values into a single array and vector, and create an index vector for the 
identification of the initial arrays and vectors.

### Arguments and returns

* c1 : array (n1,ndim) -- coordinates at n1 locations 
* z1 : vector (n1) -- sample values at c1 locations
* c2 : array (n2,ndim) -- coordinates at n2 locations 
* z2 : vector (n2) -- sample values at c2 locations
* more... : tuple -- list of ci,zi additional inputs (with i from 3 to nv)
* c : array (n1+...+nv,ndim) -- vertically stacked coordinates at all locations 
* z : vector (n1+...+nv) -- vertically stacked sample values at these locations 
* idx : vector (n1+...+nv) -- positive integer values in {1,...,nv}

The idx values normally run from 1 to nv. For avoiding the appearance of 
the value i in idx, insert [] at the corresponding places for ci and zi
(see examples below).

### Examples

* Let us first create some random 2D coordinates and values for 4 variables :

```julia-repl
julia> c1=rand(3,2); c2=rand(1,2); c3=rand(2,2); c4=rand(1,2);
       z1=randn(3); z2=randn(1); z3=randn(2); z4=randn(1);
```

*  Stack 4 variables and create idx with values in {1,2,3,4} :

```julia-repl
julia> (c,z,idx)=noidx2idx(c1,z1,c2,z2,c3,z3,c4,z4); display([c z idx]);
```

* Stack 3 variables and create idx with values in {1,3,4} :

```julia-repl
julia> (c,z,idx)=noidx2idx(c1,z1,[],[],c3,z3,c4,z4); display([c z idx]);
```

* Stack 2 variables and create idx with values in {2,3} :

```julia-repl
julia> (c,z,idx)=noidx2idx([],[],c2,z2,c3,z3); display([c z idx]);
```

* Recover separately the initial coordinates and values for variables 2 and 3 :

```julia-repl
julia> c2=c[idx.==2,:]; c3=c[idx.==3,:]; z2=z[idx.==2]; z3=z[idx.==3];
       display([c2 z2]); display([c3 z3]);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 18, 2026
* Patrick Bogaert

"""
function noidx2idx(c1,z1,c2,z2,more...)

    ### Group entries for processing as a whole

    cz=(c1,z1,c2,z2,more...)

    ### Get dimensions for number of pairs and check for issues

    nv=length(cz)/2
      if round(nv)!==nv
        @error("noidx2idx : incomplete pairs (ci,zi)'s ; number of arguments is odd and not even.")
        return
      else
        nv=Int(nv)      # number of (ci,zi)'s as an Integer
    end

    ### Build dimensions for all pairs and do unit tests

    n=Vector{Int64}(undef,nv)    # lengths of the zi's
    ndim=Vector{Int64}(undef,nv) # second dimension of the ci's

    for i in 1:nv
        ci=cz[2*i-1]    # get the ci's at position 1,3,5,...
        zi=cz[2*i]      # get the zi's at position 2,4,6,...
        
        (zi,_)=UT_z("noidx2idx",zi)
        (ci,zi,_,ni,ndimi)=UT_czidx("noidx2idx",ci,zi,[],[])
        n[i]=ni
        ndim[i]=ndimi
    end

    ### Get ndim and check for issues
    
    ndim=ndim[.!iszero.(ndim)]
    ndim=unique(ndim)
    if length(ndim)==1
        ndim=ndim[1]
    else
        @error("noidx2idx : second dimension of ci's are not identical.")
        return
    end

    ### Stack vertically the ci's and zi's

    c=Array{Union{Int64,Float64,Missing}}(undef,sum(n),ndim)
    z=Vector{Union{Int64,Float64,Missing}}(undef,sum(n))
    idx=Vector{Int64}(undef,sum(n))

    count=1
    for i in 1:nv
        if ndim==1
            c[collect(count:count+n[i]-1)].=cz[2*i-1]
        else
            c[collect(count:count+n[i]-1),:].=cz[2*i-1]
        end
        z[collect(count:count+n[i]-1)].=cz[2*i]
        count=count+n[i]
    end

    ### Create index of integer values
    
    count=1
    for i in 1:nv
        idx[count:count+n[i]-1]=i*ones(n[i])
        count=count+n[i]
    end

    return c,z,idx
end
