# Utilities : pairsindex - build the index vectors of all possible pairs of coordinates

""" 
    (idx1,idx2)=pairsindex(n)
OR\n
    (idx1,idx2)=pairsindex(n1,n2)

Function with two methods : 

* For a single vector of length n, build the index vectors for all possible 
  distinct pairs from that vector, i.e., all pairs (i,j) where i<j.
* For two vectors of length n1 and n2, build the index vectors for all pairs 
  (i,j) where i and j refer to each vector, respectively.

### Arguments and returns

* n : scalar -- length of the single vector
* idx1 : vector (n*(n-1)/2) -- positive integer values for the first index
* idx2 : vector (n*(n-1)/2) -- positive integer values for the second index
\n OR\n
* n1 : scalar -- length of the first vector
* n2 : scalar -- length of the second vector
* idx1 : vector (n1*n2) -- positive integer values for the first index
* idx2 : vector (n1*n2) -- positive integer values for the second index

### Examples

* Index vectors with only pairs for which i<j :

```julia-repl
julia> n=3; (idx1,idx2)=pairsindex(n); display([idx1 idx2]);
3×2 Matrix{Int64}:
 1  2
 1  3
 2  3
```

* Index vectors with all (i,j) pairs (i,j=1,...,n) :

```julia-repl
julia> n=3; (idx1,idx2)=pairsindex(n,n); display([idx1 idx2]);
9×2 Matrix{Int64}:
 1  1
 1  2
 1  3
 2  1
 2  2
 2  3
 3  1
 3  2
 3  3
```

* Index vectors with all (i,j) pairs (i=1,...,n1 ; j=1...,n2) :

```julia-repl
julia> n1=2; n2=3; (idx1,idx2)=pairsindex(n1,n2); display([idx1 idx2]);
6×2 Matrix{Int64}:
 1  1
 1  2
 1  3
 2  1
 2  2
 2  3
```

### Dates & authors

* Modified April 23, 2026 -- Created March 01, 2026
* Patrick Bogaert

""" 
function pairsindex(n::Int)

    ### Method for a single vector of length n

    idx1=Vector{Int}(undef,Int(n*(n-1)/2))
    idx2=Vector{Int}(undef,Int(n*(n-1)/2))
    count=0
    for i in 1:n
        for j in i+1:n      ### keep only (i,j)'s with i<j
            count+=1
            idx1[count]=i
            idx2[count]=j
        end
    end
    
    return idx1,idx2
end

function pairsindex(n1::Int,n2::Int)

    ### Method for two vectors of length n1 and n2

    idx1=Vector{Int}(undef,Int(n1*n2))
    idx2=Vector{Int}(undef,Int(n1*n2))
    count=0
    for i in 1:n1
        for j in 1:n2       ### keep all (i,j)'s
            count+=1
            idx1[count]=i
            idx2[count]=j
        end
    end

    return idx1,idx2
    
end
