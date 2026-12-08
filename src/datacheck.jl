# Data: datacheck - check typical properties and values in a data set

"""
    out=datacheck(c,z;idx=missing,verb=true,lookfor="all")

Check the occurrence of various typical values in a (set of) sample(s), along 
with the occurrence of duplicate/collocated coordinates.

All coordinates and values need to be provided as a single array and vector
whatever the number of variables. See the `noidx2idx()` function for merging 
coordinates and values of several variables as a single set of coordinates, 
values and index.

Note that elements in z with a type equal to Nothing cannot be processed 
further by this function (an early stopping is provoked after indexing these
elements). See the `datapurge()` function for solving this issue.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations
* z : vector (n) -- sample values at the c locations
* out : named tuple -- indexes with content related to the lookfor string (see hereafter)

Both c,z arguments are not mandatory and they can be assigned as empty, 
with c=[],z=[] if needed. The necessity of including c,z (and idx) 
depends on the content of the lookfor argument (see below). 

If "isproperty" is the lookfor string, then the corresponding returned index 
can be accessed by typing out.idx_isproperty (see the list of possible strings 
hereafter). A missing value is returned for indexes that are not requested or 
that cannot be built due to empty c,z,idx.

All returned indexes are vectors except the following ones that are tuples of 
two vectors : idx\\_isdupli\\_c, idx\\_isdupli\\_cidx, idx\\_iscoreg. For these indexes, 
each pair of values at the same line in these two vectors corresponds to one 
pair of the relevant lines in the c coordinates.

### Optional arguments

* idx : vector (n) -- positive integer values for indexing variables in z (default value is missing)
* verb : boolean -- verbose mode; if true, print the results (default value is true)
* lookfor : string -- specifies which property is looked for in c,z,idx.
  Possible strings are :
    * "all" : all the properties below, when feasible (default value)
    * "isnothing" : values such that isnothing(z[i])=true
    * "ismissing" : values such that ismissing(z[i])=true
    * "isnan" : values such that isnan(z[i])=true
    * "isinf" : values such that isinf(z[i])=true
    * "iszero" : values such that iszero(z[i])=true
    * "isdupli_c" : duplicate coordinates in c (whatever the value for idx)
    * "isdupli_cidx" : duplicate coordinates and variables in (c,idx)
    * "iscolloc" : collocated coordinates for all pairs of (i,j) variables
  Note that each string refers to some non empty arguments among c,z,idx :
    * "all" : (c,z,idx)
    * "isnothing" : z or (z,idx)
    * "ismissing" : z or (z,idx)
    * "isnan" : z or (z,idx)
    * "isinf" : z or (z,idx)
    * "iszero" : z or (z,idx)    
    * "isdupli_c" : c
    * "isdupli_cidx" : (c,idx)
    * "iscolloc" : (c,idx)

### Examples

* Let us assume first an arbitrary triplet (c,z,idx):
```julia-repl
julia> n=10; c=rand(n,2); z=randn(n); idx=Int.(rand(1:3,n));
       c[3,:]=c[2,:];idx[3]=idx[2];
       display([c z idx]);
```

* For the index of missing values in z:
```julia-repl
julia> out=datacheck(c,z;idx,lookfor="ismissing"); 
       display(out.idx_ismissing);
```

* For the index of duplicate coordinates when only c is specified (all other indexes are empty):
```julia-repl
julia> out=datacheck(c,[]); 
       display(out.idx_isdupli_c);
```

* For the index of duplicate and collocated coordinates when only (c,idx) are specified (all other indexes are empty):
```julia-repl
julia> out=datacheck(c,[];idx); 
       display(out.idx_isdupli_c); 
       display(out.idx_isdupli_cidx); 
       display(out.idx_iscolloc);
```

* For indexes about z when only z is specified (all other indexes are empty):
```julia-repl
julia> out=datacheck([],z); 
       display(out.idx_isnothing); 
       display(out.idx_ismissing); 
       display(out.idx_isnan); 
       display(out.idx_isinf); 
       display(out.idx_iszero);
```

### Dates & authors

* Modified June 17, 2026 -- Created March 23, 2026
* Patrick Bogaert

"""
function datacheck(c,z;idx=missing,verb=true,lookfor="all")

    ### Create the dictionary for storing results

    out=Dict{Any,Any}()
    out[:idx_isnothing]=missing
    out[:idx_ismissing]=missing
    out[:idx_isnan]=missing
    out[:idx_isinf]=missing
    out[:idx_iszero]=missing
    out[:idx_isdupli_c]=missing
    out[:idx_isdupli_cidx]=missing
    out[:idx_iscolloc]=missing

    ### Do unit tests and get dimensions

    (c,nc,ndim)=UT_c("datacheck",c,[])
    (z,nz)=UT_z("datacheck",z)
    (idx,nidx)=UT_idx("datacheck",idx)

    flag=0
    if !ismissing(idx)          # nested "if" required as isempty(missing) generates an error
        if !isempty(idx)
            flag=1              # keep track of non missing and non empty idx
            nv=unique(idx)      # list of present variables
            nvtot=length(nv)    # number of distinct variables
        end
    end

    #-----------------------------------------------------------
    ### Display dimensions (if verb=true)

    if verb==true

        println()
        println("----------- Data check -----------")
        println()       

        printstyled("Dimensions       "; color = :blue)
        if isempty(c)
            print("c: empty    ")
        else
            print("c: $nc × $ndim    ")
        end
        if isempty(z)
            print("z: empty    ")
        else
            print("z: $nz × 1    ")
        end
        if flag==0
            print("idx: missing/empty")
        else
            print("idx: $nidx × 1    ")
            print("vars: $nvtot")
        end
        println()
        if flag==1
            printstyled("n per var       "; color = :blue)
            for i in 1:nvtot
                nzi=length(idx[idx.==nv[i]])
                print(" var $(nv[i]): $nzi ")
            end
            println()    
        end
    end

    #-----------------------------------------------------------
    ### Case : isnothing values for z --> stops here is present

    if lookfor=="isnothing" || (lookfor=="all" && !isempty(z))

        if isempty(z)
            @error("datacheck : there is no z for identifying nothing values.")
            return
        else
            idx_out=findall(isnothing.(z))
            out[:idx_isnothing]=idx_out
        end
            
        if verb==true
            nout=length(idx_out)
            if nout>0
                printstyled("isnothing in z   "; color = :red)
                printstyled("$nout  "; color = :red)
                printstyled("--> remove these values (stopping here for now)"; color = :red)
                return out
            else
                printstyled("isnothing in z   "; color = :blue)
                print("$nout  ")
            end
            println()
        end
    end

    #-----------------------------------------------------------
    ### Case : ismissing values for z

    if lookfor=="ismissing" || (lookfor=="all" && !isempty(z))

        if isempty(z)
            @error("datacheck : there is no z for identifying missing values.")
            return
        else
            idx_out=findall(ismissing.(z))
            out[:idx_ismissing]=idx_out
        end

        if verb==true
            nout=length(idx_out)
            printstyled("ismissing in z   "; color = :blue)
            print("$nout  ")
            if flag==1
                print("(")
                for i in 1:nvtot
                    idxi_out=findall(ismissing.(z[idx.==nv[i]]))
                    nouti=length(idxi_out)
                    print(" var $(nv[i]): $nouti ")
                end
                print(")")
            end
            println()
        end
    end

    #-----------------------------------------------------------
    ### Case : isnan values for z

    if lookfor=="isnan" || (lookfor=="all" && !isempty(z))

        if isempty(z)
            @error("datacheck : there is no z for identifying NaN values.")
            return
        else
            idx_nan=isnan.(z)
            idx_nan[ismissing.(idx_nan)].=0   # replace missing with 0
            idx_out=findall(idx_nan)
            out[:idx_isnan]=idx_out
        end

        if verb==true
            nout=length(idx_out)
            printstyled("isnan in z       "; color = :blue)
            print("$nout  ")
            if flag==1
                print("(")
                for i in 1:nvtot
                    idxi_out=findall(skipmissing(isnan.(z[idx.==nv[i]])))
                    nouti=length(idxi_out)
                    print(" var $(nv[i]): $nouti ")
                end
                print(")")
            end
            println()
        end
    end

    #-----------------------------------------------------------
    ### Case : isinf values for z

    if lookfor=="isinf" || (lookfor=="all" && !isempty(z))

        if isempty(z)
            @error("datacheck : there is no z for identifying Inf values.")
            return
        else
            idx_inf=isinf.(z)
            idx_inf[ismissing.(idx_inf)].=0   # replace missing with 0
            idx_out=findall(idx_inf)
            out[:idx_isinf]=idx_out
        end

        if verb==true
            nout=length(idx_out)
            printstyled("isinf in z       "; color = :blue)
            print("$nout  ")
            if flag==1
                print("(")
                for i in 1:nvtot
                    idxi_out=findall(skipmissing(isinf.(z[idx.==nv[i]])))
                    nouti=length(idxi_out)
                    print(" var $(nv[i]): $nouti ")
                end
                print(")")
            end
            println()
        end
    end

    #-----------------------------------------------------------
    ### Case : iszero values for z

    if lookfor=="iszero" || (lookfor=="all" && !isempty(z))

        if isempty(z)
            @error("datacheck : there is no z for identifying null values.")
            return
        else
            idx_zero=iszero.(z)
            idx_zero[ismissing.(idx_zero)].=0   # replace missing with 0
            idx_out=findall(idx_zero)
            out[:idx_iszero]=idx_out
        end

        if verb==true
            nout=length(idx_out)
            printstyled("iszero in z      "; color = :blue)
            print("$nout  ")
            if flag==1
                print("(")
                for i in 1:nvtot
                    idxi_out=findall(skipmissing(iszero.(z[idx.==nv[i]])))
                    nouti=length(idxi_out)
                    print(" var $(nv[i]): $nouti ")
                end
                print(")")
            end
            println()
        end
    end

    #-----------------------------------------------------------
    ### Case : duplicate coordinates without idx

    if lookfor=="isdupli_c" || (lookfor=="all" && !isempty(c))

        if isempty(c)
            @error("datacheck : there is no z for identifying missing values.")
            return
        else
            (idx1_out,idx2_out)=duplicate(c)
            out[:idx_isdupli_c]=(idx1_out,idx2_out)
        end

        if verb==true
            nout=length(idx1_out)
            printstyled("Duplicates in c  "; color = :blue)
            println("$nout")
        end
    end

    #-----------------------------------------------------------
    ### Case : duplicate coordinates with idx

    if lookfor=="isdupli_cidx" || (lookfor=="all" && !isempty(c) && flag==1)

        if isempty(c) || flag==0
            @error("datacheck : there is no (c,idx) for identifying duplicates.")
            return
        else
            (idx1_out,idx2_out)=duplicate([c idx])
            out[:idx_isdupli_cidx]=(idx1_out,idx2_out)
        end

        nout=Vector{Int64}(undef,nvtot)
        for i in 1:nvtot
            idxtemp=idx[idx1_out]
            idxtemp=idxtemp[idxtemp.==nv[i]]
            nout[i]=length(idxtemp)
        end

        if verb==true
            sumnout=sum(nout)
            printstyled("Duplicates in (c,idx) "; color = :blue)
            for i in 1:nvtot
                print(" var $(nv[i]): $(nout[i])  ")
            end
            println()
        end
    end

    #-----------------------------------------------------------
    ### Case : collocated variables

    if lookfor=="iscolloc" || (lookfor=="all" && !isempty(c) && flag==1)

        if isempty(c) || flag==0
            @error("datacheck : there is no (c,idx) for identifying coregionalized variables.")
            return
        end

        nout=Vector{Int64}(undef,0)
        idx1_out=Vector{Int64}(undef,0)
        idx2_out=Vector{Int64}(undef,0) 
        one2nc=collect(1:nc)

        for i in 1:nvtot-1
            for j in i+1:nvtot
                ci=c[idx.==nv[i],:]
                cj=c[idx.==nv[j],:]
                one2nci=one2nc[idx.==nv[i]]
                one2ncj=one2nc[idx.==nv[j]]

                (idx1,idx2)=duplicate(ci,cj)
                idxi1_out=one2nci[idx1]
                idxi2_out=one2ncj[idx2]

                idx1_out=[idx1_out;idxi1_out]
                idx2_out=[idx2_out;idxi2_out]
                nout=[nout;length(idxi1_out)]
            end
        end

        out[:idx_iscolloc]=(idx1_out,idx2_out)

        if verb==true
            sumnout=sum(nout)
            printstyled("Collocated c for vars "; color = :blue)
            count=1
            for i in 1:nvtot-1
                for j in i+1:nvtot
                    print(" var $i-$j: $(nout[count])  ")
                    count=count+1
                end
            end
            println()
        end
    end

    #-----------------------------------------------------------

    if verb==true
        println("----------------------------------")
        println()
    end

    ### end of cases

    out=NamedTuple{tuple(keys(out)...)}(values(out))    # convert to named tuple
    return out
end