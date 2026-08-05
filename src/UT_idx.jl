# Sanitize : UT_idx - unit testing for vector of index

"""
    (idx,n)=UT_idx(funcname,idx)

Unit tests (UT) for sanitazing the format and the consistency of a
vector of positive integer values. An adequately formatted vector 
is returned, along with information about its length.

This function is designed to be included in any function that uses 
such a vector as positional/keyword argument. It handles all relevant 
tests, warning and error messages when needed by referring to the name 
of the caller function.

### Arguments and returns

* funcname : string -- name of the caller function
* idx : vector (n) -- positive integer values for indexing variables at n locations
* n : scalar -- length of idx

The funcname string is used for printing warning and error messages, 
by including for the sake of clarity the name of the caller function, 
but it can be modified as wished as it is only used for that purpose.

### Dates & authors

* Modified April 15, 2026 -- Created March 28, 2026
* Patrick Bogaert

"""
function UT_idx(funcname,idx)

    ### Initialize dimension

    n=0

    ### Get dimensions of idx

    if !ismissing(idx)      # nested "if" are necessary : isempty(missing) generates an error
        if !isempty(idx)
            if isa(idx,Number)
                n=1
                idx=[idx]
            elseif isa(idx,Vector)
                n=length(idx)
            else
                (n,_)=size(idx)
                @error("$funcname : index of values must be given as a vector and not as an array.")
                return
            end
        end
    end

    ### Check for content of idx
    
    if !ismissing(idx)      # nested "if" are necessary : isempty(missing) generates an error
        if !isempty(idx)   
            isint=isinteger.(idx)
            ispos=(idx.>0)
            nintpos=sum(isint .&& ispos)
            if nintpos<n
                @error("$funcname : index of values must only contain positive integer values.")
                return
            end
        end
    end

    ### Returns

    return idx,n
end
