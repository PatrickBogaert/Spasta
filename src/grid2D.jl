# Geometry : grid2D - array of 2D coordinates with corresponding grid matrices

""" 
    (c,X,Y)=grid2D(x,y)

Generate an array of 2D coordinates that contains all possible 
pairs (x[i],x[j]), along with the corresponding grid matrices 
for the x and y coordinates.

### Arguments and returns

* x : vector (nx) -- spatial coordinates along the x axis
* y : vector (ny) -- spatial coordinates along the y axis
* c  : array (nx*ny,2) -- 2D coordinates by pairing all x's and y's
* X  : array (ny,nx) -- x coordinates on the 2D grid
* Y  : array (ny,nx) -- y coordinates on the 2D grid

For X and Y arrays, x coordinates are read linewise from left to
right and y coordinates are read columnwise from top to bottom.

### Examples

* Create a c array (18,2) of 2D coordinates, along with the X and Y arrays (6,3)

```julia-repl
julia> nx=3; ny=6; (c,X,Y)=grid2D((1:nx),(1:ny));
```

* The ordering of the pairs of coordinates in c are such that : 
```julia-repl
julia> X=reshape(c[:,1],ny,nx); Y=reshape(c[:,2],ny,nx);
```
* If z is a vector of values at c coordinates, then Z=reshape(z,ny,nx) 
  allows plotting Z as a surface at x and y coordinates using surface(x,y,Z).

### Dates & authors

* Modified April 13, 2026 -- Created February 10, 2026
* Patrick Bogaert

""" 
function grid2D(x,y)
    
    ### Get dimensions

    nx=length(x) 
    ny=length(y)

    ### Create coordinates

    X=kron(x,ones(ny,1))
    Y=kron(ones(nx,1),y)
    c=[X Y]

    X=reshape(X,ny,nx)
    Y=reshape(Y,ny,nx)

    return c,X,Y
end