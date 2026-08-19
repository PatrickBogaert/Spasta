# Simulation : simucholcond - simulate conditionally values using Cholesky decomposition

"""
    z=simucholcond(c,ci,zi,modname,modpar;nsim=1,idx=missing,idxi=missing,A=missing,st=false)

Conditional simulation of Gaussian-distributed correlated values at a set of 
coordinates using a Cholesky decomposition of the covariance matrix built 
from a specified covariogram model.

This simulation method is especially recommended for simulating a large set 
of random vectors over a limited set of coordinates, as it involves factoring 
only once a (possibly large) covariance matrix. See also the `simuseqcond` 
function for an alternative simulation algorithm.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations where simulated values are sought
* ci : array (ni,ndim) -- coordinates at ni locations where values are known  
* zi : vector (ni) -- known values at coordinates ci
* modname : vector (k) -- strings with the name(s) of the covariogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* z : vector (n) -- simulated values at coordinates c

See the `model()` function for details about the covariogram model names 
and parameters encoding in modname and modpar. This function requires that 
modname only contains covariogram models.

The conditionning values should be coming from a zero-mean Gaussian distribution. 
If this is not the case, the mean should be substracted from the zi values prior 
to the use of the function.

Coordinates for simulated values can be (partly or totally) the same as those for 
conditioning values, as long as one does not try to simulate the values of a variable
at locations where this variable is already known.

### Optional arguments

* nsim : scalar -- required number of independently simulated vectors (default value is 1)
* idx : vector (n) -- positive integer values for variables to be simulated at c (default value is missing)
* idxi : vector (ni) -- positive integer values for variables known at ci (default value is missing)
* A : vector (k) --  positive definite arrays (nv,nv) that encode the (co)variances (default value is missing)
* st : boolean -- if true, first ndim-1 columns of c are spatial coordinates 
       while last column are time instants (default value is false)

If nsim is different from 1, then z is an array (n,nsim) where each column 
corresponds to one simulated random vector.

The idx vector specifies which variable is simulated at each coordinate in c, while 
the idxi vector specifies which variable is known at each coordinate in ci. Ihese
indexes can contain any mixture of integer values ranging from 1 to nv, where nv is 
the number of variables involved in the multivariate case.

See the `coregfit()` function for more details about the way A is encoding the dependence
between the nv variables in the multivariate case. The first parameter (i.e., the variance)
of (the possibly nested) (co)variogram model as specified in modpar is thus 
neglected, as the variance/covariance values are now encoded in A.

### Examples

* See the `simuchol()` function for some examples ; this function only uses ci, zi
  and idxi as additional arguments.

### Dates & authors

* Modified April 27, 2026 -- Created March 09, 2026
* Patrick Bogaert

"""
function simucholcond(c,ci,zi,modname,modpar;nsim=1,idx=missing,idxi=missing,A=missing,st=false)

    ## Do unit tests

    (modname,modpar,A,_)=UT_modA("simucholcond",modname,modpar,A)

    ### Chek for issues with inputs

    (idx1,idx2)=duplicate(c)
    if !isempty(idx1)
        if ismissing(A)
            @error("simucholcond : c cannot contain duplicate coordinates (numerical issues).")
            return
        else
            idxtemp1=idx[idx1]
            idxtemp2=idx[idx2]
            if iszero(min(abs.(idxtemp1-idxtemp2)...))
                @error("simucholcond : c cannot contain duplicate coordinates and index (numerical issues).")
                return
            end
        end
    end

    (idx1,idx2)=duplicate(c,ci)
    if !isempty(idx1)
        if ismissing(A)
            @error("simucholcond : c and ci cannot share identical coordinates (numerical issues).")
            return
        else
            idxtemp1=idx[idx1]
            idxtemp2=idxi[idx2]      
            if iszero(min(abs.(idxtemp1-idxtemp2)...))
                @error("simucholcond : c and ci cannot share identical coordinates and index (numerical issues).")
                return
            end 
        end 
    end

    ### Check for the use of covariogram model(s)

    cov0=coord2K([0 0],[0 0],modname,modpar;st)  # variance of the covariogram model(s) at null distance
    if iszero(cov0)
        @error("simucholcond : a covariogram cannot be equal to 0 at null distance ; check if a variogram is not used instead.");
    end

    ### Main section 

    n=size(c,1)

    if ismissing(A)
        K00=coord2K(c,c,modname,modpar;st)
        Kii=coord2K(ci,ci,modname,modpar;st)     
        K0i=coord2K(c,ci,modname,modpar;st)  
    else
        K00=coord2K(c,c,modname,modpar;idx1=idx,idx2=idx,A,st)
        Kii=coord2K(ci,ci,modname,modpar;idx1=idxi,idx2=idxi,A,st)
        K0i=coord2K(c,ci,modname,modpar;idx1=idx,idx2=idxi,A,st)    
    end

    K0i_invKii=K0i*inv(Kii)         
    K0_if_i=K00-K0i_invKii*K0i'         # conditional covariance matrix
    m0_if_i=K0i_invKii*zi               # conditional means vector

    L=cholesky(Symmetric(K0_if_i)).L    # Symmetric() is making sure cholesky() won't choke
    e=randn(n,nsim)
    z=L*e+kron(m0_if_i,ones(1,nsim))    # add the conditional means

    ### Reconvert z to Vector if nsim=1

    if nsim==1
        z=vec(z)
    end

    return z
end
