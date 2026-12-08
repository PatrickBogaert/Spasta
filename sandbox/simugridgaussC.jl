# Simulation : simugridgaussC - simulate values on a 2D grid by covariance factoring

"""
    (X,Y,Z)=simugridgaussC(x,y,modpar;nsim=1,rngseed=missing)

Fast simulations of zero-mean Gaussian distributed values of a 2D random 
process at the nodes of a grid, where the spatial dependence corresponds 
to a Gaussian covariogram. See the `gaussC()` function for the corresponding 
parameters of this covariogram.

This function takes advantage of (i) the separability for the 2D Gaussian 
covariogram with respect the Cartesian coordinates, and (ii) the properties
of the Kronecker product for coordinates on a regular grid. The classical 
Cholesky decomposition of the (nx\\*ny) by (nx\\*ny) covariance matrix can 
then be replaced by the decomposition of two smaller covariance matrices 
of size nx by nx and ny by ny, respectively. 

### Arguments and returns

* x : vector (nx) -- sorted coordinates at nx locations
* y : vector (ny) -- sorted coordinates at ny locations 
* modpar : array (1,2) -- parameters of the Gaussian covariogram
* X : array (ny,nx) -- values for the x coordinates on the grid
* Y : array (ny,nx) -- values for the y coordinates on the grid
* Z : array (ny,nx,nsim) -- simulated values on the grid

The 2D coordinates of the grid nodes are given by the set of 
(x[i],y[j])'s, but the spacing of the grid along both axes can be
arbitrarily chosen.

For X and Y arrays, x coordinates are read linewise from left to
right and y coordinates are read columnwise from top to bottom.
See also the `grid2D()` function. The ith simulation can be plotted
as a surface at x and y coordinates using `surface(x,y,Z[:,:,i])`.

### Optional arguments

* nsim : scalar -- required number of independent simulations (default value is 1)
* rngseed : scalar -- seed for the random number generator (defaut value is missing)

### Examples

* Surface plot for a single simulation over a 20 by 40 grid:
```julia-repl
julia> x=collect(1:20); y=collect(1:40); 
       (X,Y,Z)=simugridgaussC(x,y,[1,10]);
       using Plots; surface(x,y,Z[:,:,1])
```

### Dates & authors

* Modified November 23, 2026 -- Created March 13, 2026
* Patrick Bogaert

"""
function simugridgaussC(x,y,modpar;nsim=1,rngseed=missing)

    ### Set the seed for random number generator

    if ismissing(rngseed)
        Random.seed!()
    else
        Random.seed!(rngseed)
    end

    ### Make sure x and y are sorted

    x=sort(x)
    y=sort(y)

    ### Get dimensions

    nx=length(x)
    ny=length(y)
    n=nx*ny

    ### Compute distance and covariance matrices for x and Y

    v=modpar[1]     # variance of the process
    r=modpar[2]     # range of the Gaussian covariogram

    Dx=coord2dist(x,x)                      # distance along x axis
    Dy=coord2dist(y,y)                      # distance along y axis
    reg=0.00001                             # regularization for the Gaussian covariogram
    Kx=gaussC(Dx,1,r)+reg*diagm(ones(nx))   # covariance matrix along x axis
    Ky=gaussC(Dy,1,r)+reg*diagm(ones(ny))   # covariance matrix along y axis

    ### Cholesky decomposition 

    Lx=cholesky(Symmetric(Kx)).L        # Symmetric() is making sure cholesky() won't choke
    Ly=cholesky(Symmetric(Ky)).L
    L=kron(Lx,Ly)

    ### Simulate zero-mean unit-variance Gaussian distributed values and reshape

    Z=Array{Float64}(undef,ny,nx,nsim)  # 3D array (one layer per simulation)
    for i in 1:nsim
        e=randn(n)                      # simulate independent values
        z=L*e                           # simulate correlated values
        Z[:,:,i]=reshape(z,ny,nx)       # reshape as ny by nx array
    end
    Z=Z*sqrt(v)*(1-reg)                 # correct for variance and regularization

    ### Build corresponding X,Y matrices

    X=kron(x,ones(ny))      # build matrix of x coordinates
    Y=kron(ones(nx),y)      # build matrix of y coordinates
    X=reshape(X,ny,nx)      # reshape as ny by nx array
    Y=reshape(Y,ny,nx)

    return X,Y,Z
end
