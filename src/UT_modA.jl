# Sanitize : UT_modA - unit testing for triplet (modname,modpar,A)

"""
    (modname,modpar,A,k)=UT_modA(funcname,modname,modpar,A;parvec=false)

Unit tests (UT) for sanitazing the format and the consistency of the
(modname,modpar,A) arguments that are used in the various stochastic
prediction and simulation methods for encoding space(-time) (co)variogram 
models. Adequately formatted arguments are returned, along with information 
about their length.

This function is designed to be included in any function that uses
(modname,modpar,A) as positional/keyword arguments. It handles all 
relevant tests for ensuring that there are compatible. It generates 
the relevant warning and error messages when needed by referring to 
the name of the caller function.

### Arguments and returns

* funcname : string -- name of the caller function
* modname : vector (k) -- strings with the name(s) of the (co)variogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* A : vector (k) --  positive definite arrays (nv,nv) that encode the (co)variances
* k : length of the modname, modpar and A vectors

The funcname string is used for printing warning and error messages,
by including for the sake of clarity the name of the caller function, 
but it can be modified as wished as it is only used for that purpose.

If the A argument is not relevant, use A=[] and it will be processed 
accordingly. If some of the returns are not relevant, use the bare underscore 
notation (i.e., "_") at the position of the corresponding returns.

### Optional arguments

* parvec : boolean -- true if all parameters are stored in a single vector (default is false)

If parvec=true, no unit test is done on the length of modpar, as this
length is then equal to one whatever the length of modname.

### Examples

* The `kriging()` function checks for the compatibility of the arguments 
  that contain the definition of the space(-time) model with the following 
  call : (modname,modpar,A,nmod)=UT_modA("kriging",modname,modpar,A).

### Dates & authors

* Modified July 03, 2026 -- Created July 03, 2026
* Patrick Bogaert

"""
function UT_modA(funcname,modname,modpar,A;parvec=false)

    ### Initialize A if A=[]

    if !ismissing(A)    # isempty() does not work for missing
        if isempty(A)
            A=missing
        end
    end

    ### Fix type for modname and modparam

    if isa(modname,String)==true    # if there is a single model
        modname=[modname]           # embed String in a Vector
        modpar=[modpar]             # embed parameters in a Vector
        if !ismissing(A)
            A=[A]
        end
    end

    ### Get modname,modpar dimensions 

    nnames=length(modname)
    if parvec==false
        npar=length(modpar)
    else
        npar=nnames     # no possible check for modpar when parvec=true
    end

    ### Get unique lengths from all lengths

    if !ismissing(A)
        nA=length(A)
        nmod=unique([nnames,npar,nA])   # build a single vector of lengths
    else
        nmod=unique([nnames,npar])      # build a single vector of lengths
    end

    ### Check that it contains a single value as expected

    if length(nmod)>1               # if there is more than a single value
        if !ismissing(A)
            @error("$funcname : lengths for modname, modpar and A are not the same.")
        else
            @error("$funcname : lengths for modname and modpar are not the same")
        end
    else
        nmod=nmod[1]
    end

    ### Make sure modpar values are Float64

    # for i in 1:nmod
    #     modpar[i]=Float64.(modpar[i])
    # end

    modpar=float.(modpar)

    return (modname,modpar,A,nmod)
end