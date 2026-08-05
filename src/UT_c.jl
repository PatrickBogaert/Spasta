# Sanitize : UT_c - unit testing for coordinates as single array

"""
    (c,n,ndim)=UT_c(funcname,c,st)

Unit tests (UT) for sanitazing the format and the consistency of an
array of coordinates. An adequately formatted array is returned, 
along with information about its dimensions.

This function is designed to be included in any function that uses 
an array coordinates as positional/keyword argument. It handles all 
relevant tests, warning and error messages when needed by referring 
to the name of the caller function.

### Arguments and returns

* funcname : string -- name of the caller function
* c : array (n,ndim) -- coordinates at n locations
* st : boolean -- if true, last column of c are time instants.
* n : scalar -- first dimension of c
* ndim : scalar -- second dimension of c (with ndim>1 if st=true)

The funcname string is used for printing warning and error messages,
by including for the sake of clarity the name of the caller function, 
but it can be modified as wished as it is only used for that purpose.

If the st argument is not relevant, use st=[] and it will be processed 
accordingly. If some of the returns are not relevant, use the bare 
underscore notation (i.e., "_") at the position of the corresponding
returns.

### Dates & authors

* Modified April 15, 2026 -- Created March 28, 2026
* Patrick Bogaert

"""
function UT_c(funcname,c,st)

    ### Initialize dimensions

    n=0
    ndim=0

    ### Initialize st if st=[]

    if isempty(st)
        st=false
    end

    ### Get dimensions of c

    if !isempty(c)
        if isa(c,Number)           
            n=1
            ndim=1
            c=reshape([c],1,1)  # force a 1 by 1 array format
        elseif isa(c,Vector)       
            n=length(c)        
            ndim=1
            c=reshape(c,n,1)    # force a n1 by 1 array format
        else
            (n,ndim)=size(c)
        end
    end

    ### Check for ndim if space-time case

    if !isempty(c)
        if ndim==1 && st==true
            @error("$funcname : number of columns for coordinates must be greater than 1 when st=true.")
            return
        end
    end

    ### Returns 

    return c,n,ndim
end
