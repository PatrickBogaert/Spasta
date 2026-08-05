# Geometry : coord2dist - matrix of distances between two set of coordinates

""" 
    D=coord2dist(c1,c2;st=false)

Compute the matrix D of Euclidean distances between two set of 
Cartesian coordinates in a space of dimension ndim.

OR

    (Ds,Dt)=coord2dist(c1,c2;st=true)

Compute the matrices Ds and Dt of Euclidean distances and time 
lags between two sets of space-time Cartesian coordinates in a space 
of dimension ndim-1.

### Arguments and returns

* c1 : array (n1,ndim) -- spatial/space-time coordinates at n1 locations
* c2 : array (n2,ndim) -- spatial/space-time coordinates at n2 locations
* D : matrix (n1,n2) -- Euclidean distances (in a space of ndim dimensions)
* Ds : matrix (n1,n2) -- Euclidean distances (in a space of ndim-1 dimensions)
* Dt : matrix (n1,n2) -- time increments (in absolute value)

### Optional arguments

* st : boolean -- if true, first ndim-1 columns of c1 and c2 are spatial coordinates 
       while last column are time instants (default value is false). 
        
When st=true, the condition ndim>1 must be true.

### Examples

* When st=false (default value), compute Euclidean distances (in 2D)

```julia-repl
julia> c=[1 0; 2 0 ; 2 1]; D=coord2dist(c,c)
3×3 Matrix{Float64}:
 0.0      1.0  1.41421
 1.0      0.0  1.0
 1.41421  1.0  0.0
```
* When st=true, compute Euclidean distances (in 1D) and time increments

```julia-repl
julia> c=[1 0; 2 0 ; 2 1]; D=coord2dist(c,c); (Ds,Dt)=coord2dist(c,c,st=true); display(Ds); display(Dt);
3×3 Matrix{Float64}:
 0.0  1.0  1.0
 1.0  0.0  0.0
 1.0  0.0  0.0
3×3 Matrix{Float64}:
 0.0  0.0  1.0
 0.0  0.0  1.0
 1.0  1.0  0.0
```

### Dates & authors

* Modified April 13, 2026 -- Created February 08, 2026
* Patrick Bogaert

""" 
function coord2dist(c1,c2;st=false)

    ### Do unit tests and get dimensions

    (c1,c2,n1,n2,ndim)=UT_c1c2("coord2dist",c1,c2,st)

    ### Main section

    unit1=ones(n1,1)
    unit2=ones(n2,1)
    D=kron(unit2,c1)-kron(c2,unit1)    # differences of coordinates

    if  st==true                       # if space-time coordinates
        Ds=D[:,1:ndim-1]                   # differences of space coordinates
        Dt=D[:,ndim]                       # differences of time coordinates
        if ndim-1==1                       # if scalar spatial coordinates
            Ds=abs.(Ds)
        else
            Ds=sqrt.(sum(Ds.^2,dims=2))    # if vectorial spatial coordinates
        end
        Dt=abs.(Dt)                        # distances in time
        Ds=reshape(Ds,n1,n2)
        Dt=reshape(Dt,n1,n2)
        return Ds,Dt
    else                               # if not space-time data
        if ndim==1                         # if scalar spatial coordinates
            D=abs.(D)
        else                               # if vectorial spatial coordinates
            D=sqrt.(sum(D.^2,dims=2))      # distances in space
        end
        D=reshape(D,n1,n2)
        return D
    end
end
