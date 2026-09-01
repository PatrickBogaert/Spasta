# Simulation : simuchol - simulate values using Cholesky decomposition

"""
    z=simuchol(c,modname,modpar;nsim=1,idx=missing,A=missing,st=false)

Simulation of zero-mean Gaussian-distributed correlated values at a set of 
coordinates using a Cholesky decomposition of the covariance matrix built 
from a specified covariogram model.

This simulation method is especially recommended for simulating a large set 
of random vectors over a limited set of coordinates, as it involves factoring 
only once a (possibly large) covariance matrix. See also the `simuseq` 
function for an alternative simulation algorithm.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations where simulated values are sought
* modname : vector (k) -- strings with the name(s) of the covariogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* z : vector (n) -- simulated values at coordinates c

See the `model()` function for details about the covariogram model names 
and parameters encoding in modname and modpar. This function requires that 
modname only contains covariogram models.

### Optional arguments

* nsim : scalar -- required number of independently simulated vectors (default value is 1)
* idx : vector (n) -- positive integer values for variables to be simulated at c (default value is missing)
* A : vector (k) --  positive definite arrays (nv,nv) that encode the (co)variances (default value is missing)
* st : boolean -- if true, first ndim-1 columns of c are spatial coordinates 
       while last column are time instants (default value is false)

If nsim is different from 1, then z is an array (n,nsim) where each column 
corresponds to one simulated random vector.

The idx vector can contain any mixture of positive integer values ranging from 1 to nv, 
where nv is the number of variables involved in the multivariate case.

See the `coregfit()` function for more details about the way A is encoding the dependence
between the nv variables in the multivariate case. The first parameter (i.e., the variance)
of (the possibly nested) (co)variogram model as specified in modpar is thus 
neglected, as the variance/covariance values are now encoded in A.

### Examples

* Simulate first in 1D a single random vector of values using an exponential 
  covariogram (univariate case):
```julia-repl
julia> c=collect(1:100); modname="expoC"; modpar=[1,10];
       z=simuchol(c,modname,modpar); 
       using Plots; h=plot(c,z,label="z"); display(h);
```

* Simulate now in 1D two correlated (rho=0.9) random vectors of values using 
  an exponential covariogram (multivariate case):
```julia-repl
julia> n=size(c,1); u=Int.(ones(n)); idx=[u;2*u]; A=[1 0.9;0.9 1]; 
       z=simuchol([c;c],modname,modpar;idx,A); z1=z[1:n]; z2=z[n+1:2*n];
       using Plots; h=plot(c,[z1 z2],label=["z1" "z2"]); display(h);
```

### Dates & authors

* Modified April 27, 2026 -- Created March 08, 2026
* Patrick Bogaert

"""
function simuchol(c,modname,modpar;nsim=1,idx=missing,A=missing,st=false)

    ## Do unit tests

    (modname,modpar,A,_)=UT_modA("simuchol",modname,modpar,A)

    ### Chek for issues with inputs

    (idx1,idx2)=duplicate(c)
    if !isempty(idx1)
        if ismissing(A)
            @error("simuchol : c cannot contain duplicate coordinates (numerical issues).")
            return
        else
            idxtemp1=idx[idx1]
            idxtemp2=idx[idx2]
            if iszero(min(abs.(idxtemp1-idxtemp2)...))
                @error("simuchol : c cannot contain duplicate coordinates and index (numerical issues).")
                return
            end
        end
    end

    ### Check for the use of covariogram model(s)

    cov0=coord2K([0 0],[0 0],modname,modpar;st)   # variance of the covariogram model(s) at null distance
    if iszero(cov0)
        @error("simuchol : a covariogram cannot be equal to 0 at null distance ; check if a variogram is not used instead.");
    end

    ### Main section 

    n=size(c,1)
    
    if ismissing(A)
        K=coord2K(c,c,modname,modpar;st)
    else
        K=coord2K(c,c,modname,modpar;idx1=idx,idx2=idx,A,st)
    end

    L=cholesky(Symmetric(K)).L  # Symmetric() is making sure cholesky() won't choke
    e=randn(n,nsim)
    z=L*e

    ### Reconvert z to Vector if nsim=1

    if nsim==1
        z=vec(z)
    end

    return z

end