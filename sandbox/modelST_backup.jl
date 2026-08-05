# Models : modelST - covariogram values for space-time pairs of points

function modelST(ds,dt,modname,modpar)

    ### Use only covariance function here !!!

    vaco=copy(ds)       # set as same dimensions as d
    vaco=vaco*0         # set all initial values to 0

    nmod=length(modname)        # get number of models
    for i in 1:nmod             # loop over the models
        modnamei=modname[i]     
        modpari=modpar[i]
        if contains(modnamei,'/')   #----- case of space-time separable model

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
                modparS=[1;modpari[2:2+nparS-2]]
                kS=model(ds,modnameS,modparS)               # compute model for space component
            else                                        # otherwise set value to 1
                kS=1                                    
            end

            if !isempty(modnameT)                       # if there is a time model
                fsymbT=Symbol(modnameT)                     # get name of time model as Symbol
                fnameT=getfield(Main,fsymbT)                # get name of time model as callable function
                nparT=first(methods(fnameT)).nargs -2       # get number of time model parameters (beyond input d)
                modparT=[1;modpari[end-nparT+2:end]]        # extract time parameters and set variance equal to 1
                kT=model(dt,modnameT,modparT)               # compute model for time component
            else                                        # otherwise set value to 1
                kT=1                                    
            end

            vaco=vaco+s2*kS.*kT      # add the space-time separable model to the total

        else                            #---- case of space-time separable model
            fsymb=Symbol(modnamei);                         # get name of the model as Symbol
            vacoi=getfield(Main,fsymb)(ds,dt,modpari...)    # evaluate ith model at distance d
            vaco=vaco+vacoi
        end

    end

    return vaco
end
