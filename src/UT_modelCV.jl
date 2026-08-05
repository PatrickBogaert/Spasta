# Sanitize : UT_modelCV - unit testing for (co)variogram functions

"""
    d=UT_modelCV(funcname,d,v,r,k)

Unit tests (UT) for sanitazing the format and the consistency of the 
arguments for spatial (co)variograms models as encoded in functions. 
It does not handle the case of space-time models. An adequately 
formatted d is returned. 

This function is designed to be included in any function that encodes
a spatial (co)variogram model. It handles all relevant tests, warning 
and error messages when needed by referring to the name of the caller 
function.

### Arguments and returns

* funcname : string -- name of the caller function
* d : scalar/vector/array -- non negative distances
* v : scalar -- (co)variance (or equivalent) parameter of the model
* r : scalar -- range (or equivalent) parameter of the model
* k : scalar -- extra parameter of the model

If some of the (v,r,k) arguments are not relevant, use v=[], r=[], k=[]
and they will be processed accordingly.

### Dates & authors

* Modified April 22, 2026 -- Created April 22, 2026
* Patrick Bogaert

"""
function UT_modelCV(funcname,d,v,r,k)

    ### Check for dimension of d 

    if isa(d,Number)    # convert a scalar to a vector
        d=[d]
    end

    ### Check for negative distances (error)

    if min(d...)<0
        @error("$funcname : distances d cannot be negative.") 
        return
    end

    ### Check for value of v
    
        # --- Currently empty, as not needed : values of v cover 
        #     the real line for (cross-)covariograms and cross-variograms.

    ### Check for negative range (warning)
    
    if !isempty(r)  # needed as a comparison with [] generates an error
        if r<=0
        @warn("$funcname : parameter r must be positive.")
        end
    end

    ### Check for negative extra parameter (warning)
    
    if !isempty(k)  # needed as a comparison with [] generates an error
        if k<=0
            @warn("$funcname : parameter k must be positive.")
        end
    end

    return d
end