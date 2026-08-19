# Models : coord2K - matrix of (co)variogram values from coordinates

"""
    K=coord2K(c1,c2,modname,modpar;idx1=missing,idx2=missing,A=missing,st=false)

Compute the matrix of (co)variogram values between two set of 
coordinates contained in the arrays c1 and c2 using a specified
(co)variogram model.

### Arguments and returns

* c1 : array (n1,ndim) -- coordinates at n1 locations
* c2 : array (n2,ndim) -- coordinates at n2 locations
* modname : vector (k) -- strings with the name(s) of the (co)variogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* K  : array (n1,n2) -- (co)variogram values

### Optional arguments

* idx1 : vector (n1) -- positive integer values for variables known at c1 (default value is missing)
* idx2 : vector (n2) -- positive integer values for variables known at c2 (default value is missing)
* A : vector (k) -- positive definite arrays (nv,nv) (default value is missing)
* st : boolean -- if true, first ndim-1 columns of c1 and c2 are spatial coordinates 
       while last column are time instants (default value is false)

The idx1 and idx2 vectors can contain any mixture of positive integer values ranging 
from 1 to nv, where nv is the number of variables involved in the multivariate case.

See the `coregfit()` function for more details about the way A is encoding the dependence
between the nv variables in the multivariate case. The first parameter (i.e., the variance)
of (the possibly nested) (co)variogram model as specified in modpar is thus 
neglected, as the variance/covariance values are now encoded in A.

For the case of a single variable, note that `K=coord2K(c1,c2,modname,modpar)` is equivalent 
to using `D=coord2dist(c1,c2); K=model(D,modname,modpar)`.

### Examples

* Estimate the 3 × 3 covariance matrix between two variables at same 1D locations 
  using an exponential covariogram model with variances and covariance equal to 1 
  and 0.9, respectively :

```julia-repl
julia> c1=c2=[0,1,2]; modname="expoC"; modpar=[1,1]; idx1=[1,1,1]; idx2=[2,2,2];
       A=[1 0.9;0.9 1]; K=coord2K(c1,c2,modname,modpar;idx1,idx2,A); display(K);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 08, 2026
* Patrick Bogaert

"""
function coord2K(c1,c2,modname,modpar;idx1=missing,idx2=missing,A=missing,st=false)

    ###  ======= To be completed for the space-time case =======

    if st==true
        @error("coord2K : the space-time case is not implemented yet.")
        return
    end

    ###  ======= Uniquely for non space-time case hereafter =======

    ### If univariate case : compute K in two steps

    if ismissing(A)==true

        D=coord2dist(c1,c2)         # compute array of Euclidean distances
        K=model(D,modname,modpar)   # compute array of (co)variogram values
        return K
    end

    ### Do unit tests and get dimensions

    (c1,c2,n1,n2,_)=UT_c1c2("coord2K",c1,c2,[])

    ### Fix type for modname and modparam
  
    if isa(modname,String)==true    # if there is a single model
        modname=[modname]           # embed String in a Vector
        modpar=[modpar]             # embed parameters in a Vector
        A=[A]                       # embed A in a Vector
    end

    ### Get info for modpar and change Type Int->Float

    nmod=length(modname)            # number of nested models
    modpartemp=Vector{Union{Float64,Vector{Float64}}}(undef,nmod)
    for i in 1:nmod
        modpartemp[i]=float(modpar[i])
    end

    ### Loop over the variables

    K=Array{Float64}(undef,n1,n2)   # Initialize K array

    uniqueidx1=unique(idx1)         # get only existing variables for c1
    uniqueidx2=unique(idx2)         # get only existing variables for c2

    for i in uniqueidx1             
        for j in uniqueidx2

            idxi=findall(idx1.==i)  # get the positions where idx1 is i
            idxj=findall(idx2.==j)  # get the positions where idx2 is j

            c1temp=c1[idxi,:]       # get the relevant coordinates in c1
            c2temp=c2[idxj,:]       # get the relevant coordinates in c2

            Dtemp=coord2dist(c1temp,c2temp)             # compute corresponding matrix of distances

            for k in 1:nmod                             # build the relevant parameters for (cross-)model
                if isa(modpartemp[k],Number)            # if the model as a single parameter
                    modpartemp[k]=Float64.(A[k][i,j])       # set this parameter to variance/covariance specified in A
                else                                    # if the model has more than one parameter
                    modpartemp[k][1]=Float64.(A[k][i,j])    # set 1st parameter to variance/covariance specified in A
                end
            end

            Ktemp=model(Dtemp,modname,modpartemp)   # compute the (co)variogram values
            K[idxi,idxj]=Ktemp                      # fill K at the right places with these values
        end
    end

    return K

end