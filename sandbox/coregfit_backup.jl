# Models : coregfit - joint modeling of (cross-)(co)variograms

"""
    (A,hnew)=coregfit(D,VaCo,O,modname,modpar;tol=1e-6,nit=50,verb=false,h=missing)

Estimate the Linear Model of Coregionalization (LMC) from a set of
(cross-)(co)variograms estimates as returned by the `coreg()` function.
The algorithm is an iterative minimization of a weighted least squares 
error loss function. See [1] for more information.

The `coregfit()` and `coreg()` functions are usually intended to be run in a row.
When using covariograms models, `coregfit` might mutate the D,VaCo,O 
arguments in specific circumstances that depend on the models and on the 
collocated properties for the variables. If any change is done for the 
covariogram models in modname, do run again the `coreg()` function prior 
to running the `coregfit()` function for avoiding potential issues. 

### Arguments and returns

* D : array (nv,nv) -- tuples (nc) of mean distance in the nc intervals, so that
      D[i,j] are the mean distances for the VaCo[i,j] estimate
* VaCo : array (nv,nv) -- tuples (nc) of estimated (cross-)(co)variograms values,
         where VaCo[i,i] is the (co)variogram estimate for the ith variable, while
         VaCo[i,j] is the cross-(co)variogram estimate between variables i and j
* O : array (nv,nv) -- tuples (nc) of number of pairs in the nc intervals, so that
      O[i,j] are the number of pairs for the VaCo[i,j] estimate
* modname : vector (k) -- strings with the name(s) of the (co)variogram model(s)
* modpar : vector (k) -- initial parameters of the corresponding model(s)
* A : vector (k)-- positive definite arrays (nv,nv) that encode the (co)variances
* hnew : object -- new handle to the plot for subsequent use (only if h is not missing)

See the `coreg()` function for a detailed description of the D,VaCo,O arguments. See the `model()`
function for a detailed description of the (modname,modpar) arguments.

The A vector is encoding the dependence between the nv variables in the multivariate case. 
The ith matrix in A is encoding the variances and covariances for the ith (co)variogram model 
specified in modname, i.e. for the first parameter of the corresponding function for this model.
The first parameter of (the possibly nested) (co)variogram model as specified in modpar is thus 
neglected, as the variance/covariance values are now encoded in A.

The estimated vector of parameters for the (cross-)(co)variogram model between variables i and j 
can be extracted from A and modpar with [[A[1][i,j],modpar[1][2:end]],...,[A[k][i,j],modpar[k][2:end]]].

Note that for cross-covariogram models, a nugget effect cannot be directly estimated if there 
are no collocated values. This is checked and an error message is returned if "nugC" is included 
in modname while a pair of variable (i,j) has no collocated values, i.e., when VaCo[i,j][1] is missing. 
See also the `crosscovariogram()` function for more information about collocated values.

### Optional arguments

* tol : scalar -- maximum relative difference for estimates for two successive iterations (default value is 1e-6)
* nit : scalar -- maximum number of iterations before stopping the search algorithm (default value is 50)
* verb : boolean -- verbose mode; if true, print the results at each iteration (default value is false)
* h : object -- handle to the plot coming from the `coreg()` function (default value is missing)

The relative difference of estimates for two successive iterations is computed as the
ratio of the Frobenius norm of the A's differences between two successive iterations and
the Frobenius norm of the A's. 

The nit value is multiplied by nv*k, as the number of iterations needed to reach the minimum 
is expected to increase with the number of variables and models.

If the optional arguments h is specified, the estimated LMC is superimposed on the figure 
and a new handle hnew is returned.

### Examples

* The `coregfit()` function is intimately linked to the `coreg()` function, as the returns 
  for `coreg()` are part of the arguments for `coregfit()`. 

### References

* [1] Goulard, M. and Voltz, M. Linear coregionalization model: tools for estimation 
  and choice of cross-variogram Matrix. Mathematical Geology, Vol. 24, No. 3, 
  pp. 269-286, 1992.

### Dates & authors

* Modified April 23, 2026 -- Created March 20, 2026
* Patrick Bogaert

"""
function coregfit(D,VaCo,O,modname,modpar;tol=1e-6,nit=50,verb=false,h=missing)

    ### Get dimensions and reformat if needed

    if isa(modname,String)==true    # if there is a single model
        modname=[modname]           # embed String in a Vector
        modpar=[modpar]             # embed parameters in a Vector
    end

    modpar=float.(modpar)           # make sure modpar are not integer values
    k=length(modpar)                # number of models 
    nv=size(VaCo,1)                 # number of variables
    nc=length([D[1,1]...])          # number of distance intervals

    nit=nit*nv*k                    # increase nit with number of models

    ### Check modname for "nugC" in the list of models

    flagNugC=0
    for i in 1:k
        str=modname[i]
        if str=="nugC"
            flagNugC=1
        end
    end

    ### Check for variogram or covariogram case  

    flagCo=0
    if D[1,1][1]==0     # D[i,j][1]=0 for all (i,j) when (cross-)covariograms are used
        flagCo=1
    end

    ### Check for non-collocated pairs of variables

    flagColloc=1
    for i in 1:nv-1
        for j in i+1:nv
            if ismissing(VaCo[i,j][1])
                flagColloc=0
            end
        end
    end

    ### Error message : nugC in the list of covariogram models but no collocated values

    if flagCo==1 && flagNugC==1 && flagColloc==0
        @error("coregfit : some pairs of variables ($i,$j) do not have collocated values for estimating \"nugC\".")
        return
    end

    ### Error message : no collocated values for cross-variogram models

    if flagCo==0 && flagColloc==0
        @error("coregfit : some pairs of variables ($i,$j) do not have collocated values.")
        return
    end

     ### Remove null distance information for covariogram case with no nugC model and no collocated values

    if flagCo==1 && flagNugC==0 && flagColloc==0
        nc=nc-1                         # there is one less distance interval
        for i in 1:nv
            for j in i:nv
                temp=D[i,j]             # do that for the distances
                temp=temp[2:end]
                D[i,j]=temp
                
                temp=VaCo[i,j]          #  do that for the covariogram values
                temp=temp[2:end]
                VaCo[i,j]=temp

                temp=O[i,j]             # do that for the number of observations
                temp=temp[2:end]
                O[i,j]=temp

                if i!==j                # these are symmetric arrays
                    D[j,i]=D[i,j] 
                    VaCo[j,i]=VaCo[i,j]
                    O[j,i]=O[i,j]
                end
            end
        end
    end

    ### Check for empty distance intervals

    isnotmissing=1
    for i in 1:nv
        for j in 1:nv
            Dij=[D[i,j]...]
            if ismissing(sum(Dij))
                isnotmissing=0
            end
        end
    end
    if isnotmissing==0
        @error("coregfit : empty distance intervals are not allowed.")
        return
    end

    ### Build vector of weights

    o=zeros(nc)
    d=zeros(nc)
    for i in 1:nv
        d=d+[D[i,i]...]
        o=o+[O[i,i]...]
    end

    if iszero(d[1]) # case for (cross-)covariogram estimates
        d[1]=d[2]   # copy values of the next non-null distance
        o[1]=o[2]   # do the same for the observations
    end

    w=o./d          # vector of weights
    w=w/sum(w)      # weights must sum to one

    ### Initialize A and Frobenius norm

    VaCo_mean=Array{Union{Float64,Int}}(undef,nv,nv)
    for i in 1:nv
        for j in 1:nv
            if i!=j
                VaCo_mean[i,j]=mean(VaCo[i,j])          # compute the average value for all intervals
            else
                VaCo_mean[i,j]=max(0,mean(VaCo[i,j]))   # make sure variances are not negative 
            end
        end
    end

    A=Vector{Array{Float64}}(undef,k)
    vec_it=Array{Float64}(undef,nv*nv,k)
    for i in 1:k
        A[i]=VaCo_mean/k   # assign average value divided by number of models
        vec_it[:,i]=A[i][:]
    end

    ### Main section

    U=float.(ones(nv,nv))
    it=0 
    reldiff=Inf 

    while reldiff>tol && it<nit

        it=it+1

        for i in 1:k                    # loop over the models

            idx=1:k
            idx_i=idx[idx.!=i]          # index for keeping all models except ith one

            modname_i=modname[idx_i]    # remove ith model name
            modpar_i=modpar[idx_i]      # remove corresponding parameters
            A_i=A[idx_i]                # remove corresponding matrices

            VaCoi=_coregfitmodel(D,modname[i],modpar[i],U)      # when using raw ith model, i.e., with unit (co)variances
            VaCo_i=_coregfitmodel(D,modname_i,modpar_i,A_i)     # when removing ith model

            Delta=copy(VaCo_i)          # Build a symmetric (not positive definite) matrix
            for p in 1:nv               # for differences of values with and without ith model
                for q in p:nv
                    Delta[p,q]=VaCo[p,q].-VaCo_i[p,q] 
                    Delta[q,p]=Delta[p,q]
                end
            end

            Atemp=Array{Float64}(undef,nv,nv)   # Build a symmetric (not positive definite) matrix
            for p in 1:nv                       # with Delta and using the ith model only
                for q in p:nv
                    Atemp[p,q]=sum(w.*[Delta[p,q]...].*[VaCoi[p,q]...])
                    Atemp[q,p]=Atemp[p,q]
                end
            end

            (eigval,eigvec)=eigen(Atemp)                # factoring as eigenvalues and eigenvectors
            eigval[eigval.<=0].=max(eigval...)/1e6      # make sure eigenvalues are all positive
            Atemp=eigvec*diagm(eigval)*eigvec'          # rebuild positive definite matrix

            for p in 1:nv                       # rescale so that variance for ith model is 1
                for q in p:nv       
                    A[i][p,q]=Atemp[p,q]/sum(w.*(VaCoi[p,q].^2))
                    A[i][q,p]=A[i][p,q]
                end
            end
        end

        ### Compute the Frobenius norms and relative difference

        vec_itnew=Array{Float64}(undef,nv*nv,k)
        for i in 1:k
            vec_itnew[:,i]=A[i][:]
        end
        norm_it=sqrt(sum((vec_it[:]).^2))                   # Frobenius norm of A's at previous iteration
        norm_diff=sqrt(sum((vec_it[:]-vec_itnew[:]).^2))    # Frobenius norm of A's differences
        reldiff=norm_diff/norm_it                           # relative error
        vec_it=vec_itnew                                    # update for next iteration

        ### Display iteration results if needed

        if verb==true
            printstyled("Iteration : ",it,"   ";color = :blue)
            println("error=",reldiff)
        end
    
    end

    ### Check final result

    if it==nit && reldiff>tol 
        @warn("coregfit : tolerance still exceeded while maximum number of iterations is reached.")       
    end

    ### Do factoring to ensure final A's are all positive definite

    for i in 1:k
        (eigval,eigvec)=eigen(A[i])                 # factoring as eigenvalues and eigenvectors
        if min(eigval...)<0
            modnamei=modname[i]
            @warn("coregfit : final matrix for \"$modnamei\" was not positive definite (fixed now) ; consider changing model(s).")
        end
        eigval[eigval.<=0].=max(eigval...)/1e6      # make sure eigenvalues are all positive
        A[i]=eigvec*diagm(eigval)*eigvec'           # rebuild positive definite matrix
    end

    ### Display figure if needed

    if ismissing(h)
        return A
    else
        hnew=_coregfitplot(D,VaCo,A,modname,modpar,h)
        return A,hnew
    end
    
end

#------------------ Function for building LMC vectors of (cross-)(co)variogram values
"""
    _coregfitmodel(...)

Undocumented function used by the `coregfit()` function only.

"""
function _coregfitmodel(D,modname,modpar,A)

    if isa(modname,String)==true    # if there is a single model
        modname=[modname]           # embed String in a Vector
        modpar=[modpar]             # embed parameters in a Vector
        A=[A]                       # embed A in a Vector
    end

    k=length(modpar)                # get number of models
    nv=size(D,1)                    # get number of variables
    VaCo=Array{Tuple}(undef,nv,nv)  # initialize the return variable

    if k==0                         # if there is nothing in modname,modpar,A
        for i in 1:nv
            for j in 1:nv  
                nc=length(D[i,j])  
                VaCo[i,j]=Tuple(zeros(nc))  # fill return variable with 0's
            end
        end
    else
        for i in 1:nv
            for j in 1:nv
                d=[D[i,j]...]               # extract vector of distances
                modparij=modpar             # extract parameters for ith model
                for p in 1:k                # replace first modpar values with those from A

                    if isa(modparij[p],Number)      # model has a single parameter (i.e., nugget)
                        modparij[p]=A[p][i,j]
                    else
                        modparij[p][1]=A[p][i,j]    # model has several parameters
                    end
                end
                vaco=model(d,modname,modparij); # build the (co)variogram model
                VaCo[i,j]=Tuple(vaco)           # convert to Tuple
                VaCo[j,i]=VaCo[i,j]             # matrix must be symmetric
            end
        end
    end

    return VaCo
end

#------------------ Function for plotting the estimated (cross-)(co)variogram models
"""
    _coregfitplot(...)

Undocumented function used by the `coregfit()` function only.

"""
function _coregfitplot(D,VaCo,A,modname,modpar,h)

    nv=size(VaCo,1)
    k=length(modpar)            # number of models 

    backend_init = backend()    # store current backend for Plots
    backend(:gr)                # switch to GR backend for Plots

    count=0
    hnew=deepcopy(h)            # copy figure h to figure hnew
    for i in 1:nv               # double loop over the variables
        for j in 1:nv
            count=count+1
            if i<=j
                for p in 1:k                    # loop over the models
                    if isa(modpar[p],Number)    # if model has a single parameter (i.e., nugget)
                        modpar[p]=A[p][i,j]
                    else
                        modpar[p][1]=A[p][i,j]  # if model has several parameters
                    end
                end
                d=[D[i,j]...]                   # extract distance vector
                vaco=model(d,modname,modpar)    # values for the (cross-)(co)variogram model
                plot!(hnew,
                    subplot=count,
                    d,vaco,
                    linecolor=:red
                )
            end
        end
    end

    display(hnew)
    backend(backend_init)       # change backend to initial one

    return hnew
end