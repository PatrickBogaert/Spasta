function resample(zloc)

    # zloc : a vector of scalar or vectors in a local neighbourhood
    # Example : zloc=[1,rand(100000),2,rand(100000)]

    nloc=length(zloc)           # number of locations in local neighbourhood$
    w=ones(nloc)                # fictitious kriging weights

    ### Build the resampled vector of vectors

    nsamp=[]                    # initialize vector sample sizes
    for i in 1:nloc             # loop over the locations
        nsampi=length(zloc[i])       # get ith sample size
        nsamp=push!(nsamp,nsampi)    # store result
    end
    maxnsamp=max(nsamp...)      # maximum sample size over all locations

    zlocMC=Array{Union{Int,Float64}}(undef,nloc,maxnsamp)
    for i in 1:nloc             # loop over the locations
        if nsamp[i]==1
            zlocMC[i,:]=zloc[i]*ones(1,maxnsamp)    # repeat same single value
        else
            zlocMC[i,:]=(rand(zloc[i],maxnsamp))'   # resample 
        end
    end

    ### Do the Monte Carlo predictions

    zk_MC=[]
    for j in 1:maxnsamp
        wt=w'
        zk_MCi=wt*zlocMC[:,j]
        zk_MC=push!(zk_MC,zk_MCi)
    end

    mk=mean(zk_MC)
    vk=var(zk_MC)

    return mk,vk

end