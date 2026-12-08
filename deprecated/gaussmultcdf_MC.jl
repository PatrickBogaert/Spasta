""" 
    gaussmulcdf_MC(void...;kwvoid...)

Deprecated function name; use `gaussmultprob_MC()` instead.

""" 
function gaussmultcdf_MC(void...;kwvoid...)

    @error("gaussmulcdf_MC : deprecated function name; use gaussmultprob_MC() instead.")
    return nothing
end