# Utilities : duplicate - find the indexes of repeated/identical coordinates

""" 
    (idx1,idx2)=duplicate(c)
OR\n
    (idx1,idx2)=duplicate(c1,c2)

Function with two methods : 

* For a single array c, find the indexes of the repeated coordinates.
* For two arrays c1 and c2, find the indexes of the coordinates that 
  are identical in c1 and in c2.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations
* idx1 : vector (k) -- positive integer values for the 1st index
* idx2 : vector (k) -- positive integer values for the 2nd index, with idx2[i]>idx1[i]\n
OR\n
* c1 : array (n1,ndim) -- coordinates at n1 locations
* c2 : array (n2,ndim) -- coordinates at n2 locations
* idx1 : vector (k) -- positive integer values for the 1st index
* idx2 : vector (k) -- positive integer values for the 2nd index

In both cases, (idx1[i],idx2[i]) is the index of the lines for the ith duplicate.
If no duplicate is found, then empty vectors idx1 and idx2 are returned.

### Examples

* Find duplicate coordinate [1 1] in a single array c :

```julia-repl
julia> c=[1 1;2 1;1 1;3 2;1 1]; (idx1,idx2)=duplicate(c); 
       display(c); display([idx1 idx2]);
```

* Find duplicates coordinate [1 2] in two arrays c1 and c2 :

```julia-repl
julia> c1=[1 1;1 2;1 3]; c2=[1 2;0 2;0 3]; (idx1,idx2)=duplicate(c1,c2);
       display(c1); display(c2); display([idx1 idx2]);
```

### Dates & authors

* Modified April 24, 2026 -- Created March 16, 2026
* Patrick Bogaert

"""
function duplicate(c)

    ### Intialize indexes

    idx1=Vector{Int64}(undef,0)
    idx2=Vector{Int64}(undef,0)

    ### Build indexes
    
    D=coord2dist(c,c)           # compute matrix of distances    
    idx=findall(iszero.(D))     # find all Cartesian indexes with null distance
    n=length(idx)
    for i in 1:n
        push!(idx1,idx[i][1])   # extract first index of Cartesian indexes
        push!(idx2,idx[i][2])   # extract second index of Cartesian indexes
    end
    isupper=(idx2.>idx1)        # keep only upper diagonal indexes
    idx1=idx1[isupper]
    idx2=idx2[isupper]

    return idx1,idx2
end

function duplicate(c1,c2)

    ### Intialize indexes

    idx1=Vector{Int64}(undef,0)
    idx2=Vector{Int64}(undef,0)

    ### Get dimensions

    if isa(c1,Number) || isa(c1,Vector)
        ndim1=1
    else
        ndim1=size(c1,2)
    end

    if isa(c2,Number) || isa(c2,Vector)
        ndim2=1
    else
        ndim2=size(c2,2)
    end

    ### Chek for inputs

    if ndim1!==ndim2
        @error("duplicate : c1 and c2 must have same number of columns.")
        return
    end

    ### Build indexes

    D=coord2dist(c1,c2)         # compute matrix of distances
    idx=findall(iszero.(D))     # find all Cartesian indexes with null distance
    n=length(idx)
    for i in 1:n
        push!(idx1,idx[i][1])   # extract first index of Cartesian indexes
        push!(idx2,idx[i][2])   # extract second index of Cartesian indexes
    end

    return idx1,idx2
end