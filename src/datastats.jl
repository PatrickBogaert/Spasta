# Data : datastats - summarize classical statistics for a data set

"""
    out=datastats(c,z;idx=missing,verb=true)

Compute the main classical univariate (multivariate) statistics that briefly
summarize the information content in a (set of) sample(s). Contagious and 
non-processable values {nothing, missing, NaN, Inf} are automatically 
removed from the data. See also the `datacheck()` function for additional 
information about the content of the (set of) sample(s).

All coordinates and values need to be provided as a single array and vector
whatever the number of variables. See the `noidx2idx()` function for merging 
coordinates and values of several variables as a single set of coordinates, 
values and index.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations
* z : vector (n) -- sample values at the c locations
* out : named tuple -- values for various statistics :
  * out.vec_min : minimum 
  * out.vec_q1 : first quartile
  * out.vec_q2 : second quartile (median)
  * out.vec_q3 : third quartile
  * out.vec_max : maximum 
  * out.vec_mean : arithmetic mean 
  * out.vec_std : standard deviation (uncorrected)
  * out.vec_skew : skewness (standardized)
  * out.array_corrP : Pearson's correlation
  * out.array_corrS : Spearman's correlation

The z argument is mandatory, but c=[] can be used too. The necessity 
of including c (and idx, see below) depends on the requested statistics : 
* for (min,q1,q2,q3,max,mean,std,skew) : use z or (z,idx)
* for (corrP,corrS) : use (c,z,idx)

### Optional arguments

* idx : vector (n) -- positive integer values for indexing variables in z (default value is missing)
* verb : boolean -- verbose mode; if true, print the results (default value is true)

### Examples

* Return all statistics for a random sample when there is no idx:
```julia-repl 
julia> c=rand(100,2); z=randn(100); out=datastats(c,z);
```

* Doing the same now when there is idx (but no collocated values):
```julia-repl 
julia> u=Int.(ones(50)); idx=[u;2*u]; out=datastats(c,z;idx);
```

* Doing the same now with idx and collocated values ; print correlations too:
```julia-repl 
julia> c=rand(50,2); c=[c;c]; out=datastats(c,z;idx); display(out.array_corrP);
```

### Dates & authors

* Modified June 18, 2026 -- Created March 24, 2026
* Patrick Bogaert

"""
function datastats(c,z;idx=missing,verb=true)

    ### Create the dictionary for storing results

    out=Dict{Any,Any}()
    out[:vec_min]=missing
    out[:vec_q1]=missing
    out[:vec_q2]=missing
    out[:vec_q3]=missing
    out[:vec_max]=missing
    out[:vec_min]=missing
    out[:vec_mean]=missing
    out[:vec_std]=missing
    out[:vec_skew]=missing
    out[:array_corrP]=missing
    out[:array_corrS]=missing

    ### Do unit tests and get dimensions

    (c,nc,ndim)=UT_c("datastats",c,[])
    (z,nz)=UT_z("datastats",z)
    (idx,nidx)=UT_idx("datastats",idx)

    flag=0
    if !ismissing(idx)
        if !isempty(idx)
            flag=1              # keep track of non missing and non empty idx
            nv=unique(idx)      # list of present variables
            nvtot=length(nv)    # number of distinct variables
        end
    end

    #-----------------------------------------------------------
    ### Remove all (c,z,idx) for z in {nothing,missing,NaN,Inf} 
    ### Do it IN THIS ORDER (nothing first, missing afterwards)

    one2n=collect(1:nz)
    ztemp=copy(z)

    ispurged=isnothing.(ztemp)
    one2n=one2n[.!ispurged]
    ztemp=ztemp[.!ispurged]

    ispurged=ismissing.(ztemp)
    one2n=one2n[.!ispurged]
    ztemp=ztemp[.!ispurged]

    ispurged=isnan.(ztemp)
    one2n=one2n[.!ispurged]
    ztemp=ztemp[.!ispurged]

    ispurged=isinf.(ztemp)
    one2n=one2n[.!ispurged]
    ztemp=ztemp[.!ispurged]

    z=z[one2n]
    nz_old=nz
    nz=length(z)

    if !isempty(c) 
        c=c[one2n,:]
        nc=nz
    end

    if flag==1
        idx=idx[one2n]
        nidx=nz
        nvtot_old=nvtot
        nv=unique(idx)          # list of present variables
        nvtot=length(nv)        # number of distinct variables
    end

    if nz==0 
        nc=0
        nidx=0
    end
   
    #-----------------------------------------------------------
    ### Get (min,max,mean,q1,q2,q3,std,skew)  for all variables

    if flag==0
        out[:vec_min]=[min(z...)]
        out[:vec_max]=[max(z...)]
        out[:vec_q1]=[quantile(z, 0.25)]
        out[:vec_q2]=[quantile(z, 0.50)]
        out[:vec_q3]=[quantile(z, 0.75)]
        out[:vec_mean]=[mean(z)]
        out[:vec_std]=[std(z)]    
        out[:vec_skew]=[skewness(float.(z))]
    else
        out[:vec_min]=Vector{Union{Float64,Int}}(undef,nvtot)
        for i in 1:nvtot
            out[:vec_min][i]=min(z[idx.==nv[i]]...)
        end

        out[:vec_min]=Vector{Union{Float64,Int}}(undef,nvtot)
        for i in 1:nvtot
            out[:vec_min][i]=min(z[idx.==nv[i]]...)
        end

         out[:vec_max]=Vector{Union{Float64,Int}}(undef,nvtot)
        for i in 1:nvtot
            out[:vec_max][i]=max(z[idx.==nv[i]]...)
        end

        out[:vec_mean]=Vector{Union{Float64,Int}}(undef,nvtot)
        for i in 1:nvtot
            out[:vec_mean][i]=mean(z[idx.==nv[i]])
        end

        out[:vec_q1]=Vector{Union{Float64,Int}}(undef,nvtot)
        for i in 1:nvtot
            out[:vec_q1][i]=quantile(z[idx.==nv[i]],0.25)
        end

        out[:vec_q2]=Vector{Union{Float64,Int}}(undef,nvtot)
        for i in 1:nvtot
            out[:vec_q2][i]=quantile(z[idx.==nv[i]],0.50)
        end

        out[:vec_q3]=Vector{Union{Float64,Int}}(undef,nvtot)
           for i in 1:nvtot
            out[:vec_q3][i]=quantile(z[idx.==nv[i]],0.75)
        end

        out[:vec_std]=Vector{Union{Float64,Int}}(undef,nvtot)
        for i in 1:nvtot
            out[:vec_std][i]=std(z[idx.==nv[i]])
        end
    
        out[:vec_skew]=Vector{Union{Float64,Int}}(undef,nvtot)
        for i in 1:nvtot
            out[:vec_skew][i]=skewness(float.(z[idx.==nv[i]]))
        end
    end

    #-----------------------------------------------------------
    ### Get (corrP,corrS)  for all variables

    if flag==1 && !isempty(c)

        out[:array_corrP]=Array{Any}(undef,nvtot,nvtot)
        out[:array_corrS]=Array{Any}(undef,nvtot,nvtot) 

        for i in 1:nvtot 
            out[:array_corrP][i,i]=1
            out[:array_corrS][i,i]=1 
        end

        ncoll=Array{Int}(undef,nvtot,nvtot)
        for i in 1:nvtot-1
            for j in i+1:nvtot

                ci=c[idx.==nv[i],:]
                cj=c[idx.==nv[j],:]
                zi=z[idx.==nv[i]]
                zj=z[idx.==nv[j]]
                (idxi,idxj)=duplicate(ci,cj)

                if isempty(idxi)
                    out[:array_corrP][i,j]=missing
                    out[:array_corrP][j,i]=out[:array_corrP][i,j]
                    out[:array_corrS][i,j]=missing
                    out[:array_corrS][j,i]=out[:array_corrS][i,j]     
                    ncoll[i,j]=0               
                else
                    out[:array_corrP][i,j]=cor(zi[idxi],zj[idxj])
                    out[:array_corrP][j,i]=out[:array_corrP][i,j]
                    out[:array_corrS][i,j]=corspearman(float.(zi[idxi]),float.(zj[idxj]))
                    out[:array_corrS][j,i]=out[:array_corrS][i,j]     
                    ncoll[i,j]=length(zi[idxi])          
                end
            end
        end
    end

    #-----------------------------------------------------------
    ### Display results (if verb=true)

    if verb==true

        fmt_txt_short="%10s"    # set format for printing short text string  
        fmt_num_short="%10.2f"  # set format for printing short floating point string 
        fmt_num_long="%10.4g"   # set format for printing long floating point string
        fmt_num_int="%10.d"     # set format for printing integer

        println()
        println("----------- Summary statistics -----------")
        println()

        printstyled("Initial z    "; color = :blue)
        println("  n=",nz_old)

        printstyled("Removed z    "; color = :blue)
        println("  n=",nz_old-nz)
        if flag==1
            printstyled("Removed vars   "; color = :blue)
            println(nvtot_old-nvtot)
        end
        
        if (nz!==nz_old)>0
            if flag==1
                printstyled("For removed z and vars, use `datacheck` for information per variable."; color = :green)
            else 
                printstyled("For removed z, use `datacheck` for information per variable."; color = :green)
            end
        println()
        end

        printstyled("Dimensions     "; color = :blue)
        if isempty(c)
            print("c: empty   ")
        else
            print("c: $nc×$ndim   ")
        end
        if isempty(z)
            print("z: empty   ")
        else
            print("z: $nz×1   ")
        end
        if flag==0
            print("idx: missing/empty")
        else
            print("idx: $nidx×1   ")
            print("vars: $nvtot")
        end

        println()
        s=cfmt(fmt_txt_short,"Statistics");printstyled(s; color = :blue)
        s=cfmt(fmt_txt_short,"n");printstyled(s; color = :blue)   
        s=cfmt(fmt_txt_short,"min");printstyled(s; color = :blue)
        s=cfmt(fmt_txt_short,"q1");printstyled(s; color = :blue)
        s=cfmt(fmt_txt_short,"q2");printstyled(s; color = :blue)
        s=cfmt(fmt_txt_short,"q3");printstyled(s; color = :blue)
        s=cfmt(fmt_txt_short,"max");printstyled(s; color = :blue)      
        println()

        if flag==0
            s=cfmt(fmt_txt_short," ");print(s)
            s=cfmt(fmt_num_int,nz);print(s)
            s=cfmt(fmt_num_long,out[:vec_min][1]);print(s)
            s=cfmt(fmt_num_long,out[:vec_q1][1]);print(s)
            s=cfmt(fmt_num_long,out[:vec_q2][1]);print(s)
            s=cfmt(fmt_num_long,out[:vec_q3][1]);print(s)
            s=cfmt(fmt_num_long,out[:vec_max][1]);print(s)
            println()
        else
            for i in 1:nvtot
                s=cfmt(fmt_txt_short,"var $(nv[i]):");print(s)
                nzi=length(idx[idx.==nv[i]])
                s=cfmt(fmt_num_int,nzi);print(s)
                s=cfmt(fmt_num_long,out[:vec_min][i]);print(s)
                s=cfmt(fmt_num_long,out[:vec_q1][i]);print(s)
                s=cfmt(fmt_num_long,out[:vec_q2][i]);print(s)
                s=cfmt(fmt_num_long,out[:vec_q3][i]);print(s)
                s=cfmt(fmt_num_long,out[:vec_max][i]);print(s)
                println()
            end
        end

        s=cfmt(fmt_txt_short," ");printstyled(s; color = :blue)
        s=cfmt(fmt_txt_short,"mean");printstyled(s; color = :blue)
        s=cfmt(fmt_txt_short,"std");printstyled(s; color = :blue)
        s=cfmt(fmt_txt_short,"skew");printstyled(s; color = :blue)    
        println()

        if flag==0
            s=cfmt(fmt_txt_short," ");print(s)
            s=cfmt(fmt_num_long,out[:vec_mean][1]);print(s)
            s=cfmt(fmt_num_long,out[:vec_std][1]);print(s)
            s=cfmt(fmt_num_long,out[:vec_skew][1]);print(s)
            println()
        else
            for i in 1:nvtot
                s=cfmt(fmt_txt_short,"var $(nv[i]):");print(s)
                s=cfmt(fmt_num_long,out[:vec_mean][i]);print(s)
                s=cfmt(fmt_num_long,out[:vec_std][i]);print(s)
                s=cfmt(fmt_num_long,out[:vec_skew][i]);print(s)
                println()
            end
        end

        if flag==1 && !isempty(c)
            s=cfmt(fmt_txt_short," ");printstyled(s; color = :blue)
            s=cfmt(fmt_txt_short,"Pearson");printstyled(s; color = :blue)
            s=cfmt(fmt_txt_short,"Spearman");printstyled(s; color = :blue)
            println()
            for i in 1:nvtot-1
                for j in i+1:nvtot
                    s=cfmt(fmt_txt_short,"vars $(nv[i])-$(nv[j]):");print(s)
                    if !ismissing(out[:array_corrP][i,j])
                        s=cfmt(fmt_num_short,out[:array_corrP][i,j]);print(s)
                        s=cfmt(fmt_num_short,out[:array_corrS][i,j]);print(s)
                    end
                    s=cfmt(fmt_txt_short,"(n=$(ncoll[i,j]))");print(s)
                    println()
                end
            end
        end

        println("------------------------------------------")
        println()

    end # if verb==true

    #-----------------------------------------------------------
    ### end of cases

    out=NamedTuple{tuple(keys(out)...)}(values(out))    # convert to named tuple
    return out
end