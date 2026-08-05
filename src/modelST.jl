# Models : modelST - covariogram values for space-time pairs of points

"""
    co=modelST(ds,dt,modname,modpar)

Compute the value of the space-time covariogram for pairs of points that are 
separated by given Euclidean distances and time increments, based on the definition 
of a (possibly nested) space-time model.

This function can only be used for space-time covariogram models and cannot
be used for space-time variogram models.

### Arguments and returns

* ds : scalar/vector/array -- spatial distances for which covariogram values are sought
* dt : scalar/vector/array -- time increment for which covariogram values are sought
* modname : vector (k) -- strings with the name(s) of the covariogram model(s)
* modpar : vector (k) -- parameters of the corresponding model(s)
* co : scalar/vector/array -- covariogram values at ds,dt

The function operates on scalar, vector and array of any dimensions for 
ds,dt (that are non-negative valued and must have same sizes) and will 
return co with same dimensions.

### Examples

* Do refer to the [documentation](../doc/index.md) in Markdown format for 
  a detailed presentation about the way space-time (co)variogram models are 
  encoded in the modname and modpar arguments.

### Dates & authors

* Modified July 02, 2026 -- Created July 01, 2026
* Patrick Bogaert

"""
function modelST(ds,dt,modname,modpar)

    ### Do unit tests, get dimensions and check for issues

    (modname,modpar,_,nmod)=UT_modA("modelST",modname,modpar,[])

    if min(ds...)<0
        @error("modelST : spatial distances cannot be negative.")
        return
    end

    if min(dt...)<0
        @error("modelST : time increments cannot be negative.")
        return
    end

    ### Sum up the various models

    co=copy(ds)             # set as same dimensions as d
    co=co*0                 # set all initial values to 0

    for i in 1:nmod
        modnamei=modname[i]     
        modpari=modpar[i]
        if contains(modnamei,'/')       #----- case of space-time separable model

            modnameST=split(modnamei,'/')       # split space-time model based on '/' delimiter
            modnameS=modnameST[1]               # space model only (this is a Substring type)
            modnameS=convert(String,modnameS)   # convert Substring to String type
            modnameT=modnameST[2]               # time model only (this is a Substring type)
            modnameT=convert(String,modnameT)   # convert Substringto String type
            s2=modpari[1]                       # first parameter is variance

            if !isempty(modnameS)                       # if these is a space model
                fsymbS=Symbol(modnameS)                     # get name of space model as Symbol
                fnameS=getfield(Main,fsymbS)                # get name of space model as callable function
                nparS=first(methods(fnameS)).nargs -2       # get number of space model parameters (beyond input d)
                modparS=[1;modpari[2:2+nparS-2]]            # extract space parameters and set variance equal to 1
                coS=model(ds,modnameS,modparS)              # compute model for space component
            else                                        # otherwise set value to 1
                coS=1                                    
            end

            if !isempty(modnameT)                       # if there is a time model
                fsymbT=Symbol(modnameT)                     # get name of time model as Symbol
                fnameT=getfield(Main,fsymbT)                # get name of time model as callable function
                nparT=first(methods(fnameT)).nargs -2       # get number of time model parameters (beyond input d)
                modparT=[1;modpari[end-nparT+2:end]]        # extract time parameters and set variance equal to 1
                coT=model(dt,modnameT,modparT)               # compute model for time component
            else                                        # otherwise set value to 1
                coT=1                                    
            end

            co=co+s2*coS.*coT                   # add the space-time separable model to the total

        else                            #---- case of space-time separable model
            fsymb=Symbol(modnamei);                     # get name of the model as Symbol
            coi=getfield(Main,fsymb)(ds,dt,modpari...)  # evaluate ith model at distances ds and time increments dt
            co=co+coi
        end

    end

    return co
end
