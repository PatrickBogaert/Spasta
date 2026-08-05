# Sanitize : UT_idxidxname - unit testing for vectors of index and index names

"""
    (idx,idxname,n,nn)=UT_idxidxname(funcname,idx,idxname)

Unit tests (UT) for sanitazing the format and the consistency of the
index and index names vectors. Adequately formatted vectors are
returned, along with information about their length.

This function is designed to be included in any function that uses 
such vectors as positional/keyword arguments. It handles all relevant 
tests, warning and error messages when needed by referring to the name 
of the caller function.

### Arguments and returns

* funcname : string -- name of the caller function
* idx : vector (n) -- positive integer values for indexing variables at n locations
* idxname : vector (nn) -- strings with the names for the idx values 
* n : scalar -- length of idx
* nn : scalar -- length of idxname (with nn>=max(idx...)>=n)

If idxname=missing but idx is given, a default idxname is automatically generated,
with idxname=["Var 1",...,"Var nv"], where nv=max(idx...).

The funcname string is used for printing warning and error messages, 
by including for the sake of clarity the name of the caller function, 
but it can be modified as wished as it is only used for that purpose.

### Dates & authors

* Modified April 16, 2026 -- Created April 16, 2026
* Patrick Bogaert

"""
function UT_idxidxname(funcname,idx,idxname)

    ### Initialize dimensions

    n=0
    nn=0

    ### Get dimensions of idxname

    (idx,n)=UT_idx(funcname,idx)

    if !ismissing(idxname)      # nested "if" are necessary : isempty(missing) generates an error
        if !isempty(idxname)
            if isa(idxname,String)
                nn=1
                idxname=[idxname]
            elseif isa(idxname,Vector)
                nn=length(idxname)
            else
                (nn,_)=size(idxname)
                @error("$funcname : indexname must be given as a vector and not as an array.")
                return
            end
        end
    end

    ### Check for consistency of idxname with idx content

    if !ismissing(idxname)      # nested "if" are necessary : isempty(missing) generates an error
        if !isempty(idxname) 
            nv=max(idx...)
            if nv>nn
                @error("$funcname : length of indexname must be at least equal to max(idx...).")
                return
            end
        end
    end

    ### Check for content of idxname
    
    if !ismissing(idxname)      # nested "if" are necessary : isempty(missing) generates an error
        if !isempty(idxname)   
            alltypes=eltype.(idxname)
            alltypes=unique(alltypes)
            if length(alltypes)>1 ||  alltypes[1]!==Char
                @error("$funcname : indexname must only contain strings or characters.")
                return
            end
        end
    end

    ### At last, build default idxname if idxname is missing

    if !ismissing(idx) && ismissing(idxname)
        nv=max(idx...)
        idxname=Vector{String}(undef,0);
        for i in 1:nv
            push!(idxname,"Var $i")
        end
        nn=nv
    end

    ### Returns

    return idx,idxname,n,nn
end