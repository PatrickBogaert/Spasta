# Stats : designmatrix - design matrix for multivariate polynomial linear regression

""" 
    X=designmatrix(c,deg)

Design matrix X associated with a multivariate polynomial linear regression
model Y=X*b+e built from the variables in c, where each column of c corresponds 
to the values of a variable and where each column in X corresponds to a term in
the regression model. Each term is either a single variable raised to an integer
power or is an interaction term corresponding to the product of two variables.

### Arguments and returns

* c : array (n,ndim) -- n values for the ndim variables
* deg : array (ndim,ndim) -- lower triangular matrix of integers that specify the degree of each term
* X : array (n,k) -- design matrix where each column of X is a distinct term in the regression model

The ith diagonal element deg[i,i] is the maximum power for the ith variable; all terms with 
this variable raised to power from 1 to deg[i,i] are included in the model. The off-diagonal element 
deg[i,j]=1 (with i>j) indicates the presence of an interaction term defined as the product 
of the ith and jth variables. All other off-diagonal elements deg[i,j] where i<j are discarded.

The first column of X is always equal to 1. For subsequent columns, the deg matrix is read columwise
and each non null deg[i,j] value (with i>=j) is considered in turn for building the subsequent columns 
of X. When deg[i,i]=p, all power of c[,:i] from 1 to p are added as successive columns in X. When 
deg[i,j]=1, the corresponding interaction term is added as a single column in X.

The deg matrix will accept any positive integer values p for its diagonal elements, so polynomial models 
of arbitrary orders can be built from it. However, off-diagonal elements are restricted to be 0 
(no interaction term) or 1 (interaction term).

### Examples

Let us assume that x,y,z are 3 vectors (variables) with n values each.

*  If c=[x y z], we then have for the model Y = b0 + b1\\*x + b2\\*y + b3\\*z + e 
   the result X=[ones(n,1) x y z]. E.g., :

```julia-repl
julia> c=rand(5,3); deg=[1 0 0 ; 0 1 0 ; 0 0 1]; X=designmatrix(c,deg);
       display(c); display(deg); display(X)
```

*  If c=[x y], we then have for the model Y = b0 + b1\\*x + b2\\*x\\*y + b3\\*y + e 
   the result X=[ones(n,1) x x.*y y]. E.g., :

```julia-repl
julia> c=rand(5,2); deg=[1 0 ; 1 1]; X=designmatrix(c,deg);
       display(c); display(deg); display(X)
```

* If c=[x y], we then have for the model b0 + b1\\*x + b2\\*x^2 + b3\\*x\\*y + b4\\*y + b5\\*y^2 + e 
  the result X=[ones(n,1) x x.^2 x.*y y y.^2]. E.g., :
```julia-repl
julia> c=rand(5,2); deg=[2 0 ; 1 2]; X=designmatrix(c,deg);
       display(c); display(deg); display(X)
```
  
### Dates & authors

* Modified April 19, 2026 -- Created February 16, 2026
* Patrick Bogaert

""" 
function designmatrix(c,deg)

    n=size(c,1)

    ### Specific case when c is a single column 

    if isa(deg,Number)
        X=Array{Float64}(undef,n,deg+1) 
        X[:,1]=ones(n,1)
        for i=1:deg
            X[:,i+1]=c.^i
        end
        return X
    end

     ### Other cases when more than one column

    idx=findall(deg.!=0)    # find non null terms
    nidx=length(idx)        # number of non null terms
    sumdeg=0
    degvec=[]
    for i in 1:nidx
        degi=deg[idx[i,:]]      # get degree for each term
        push!(degvec,degi[1])   # store result in degvec
        sumdeg=sumdeg+degi[1]   # sumdeg is number of column in X
    end   

    ### Build column of X and check for issues

    X=Array{Float64}(undef,n,sumdeg)    # number of column is sum of degrees
    count=1;                            # initialize counter
    for i in 1:nidx                     # loop over non null terms

        idx1=idx[i,1][1]                # line number
        idx2=idx[i,1][2]                # column number

        if idx2>idx1
            @error("designmatrix : matrix of degrees must be lower triangular.")
            return
        end

        if idx1!==idx2 && degvec[i]>1
            @error("designmatrix : only use product of two variables as interactions terms.")
            return
        end

        if idx1==idx2                   # if it is a direct term
            for j in 1:degvec[i]
                X[:,count]=c[:,idx1].^j
                count=count+1
            end
        else                            # if it is an interaction term
            for j in 1:degvec[i]
                X[:,count]=c[:,idx1].*c[:,idx2]
                count=count+1
            end
        end
    end   

    X=[ones(n) X] # add column that corresponds to independent term

    return X
end
