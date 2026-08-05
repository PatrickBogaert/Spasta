# Sanitize : UT_c1c2 - unit testing for coordinates as pair of arrays

"""
    (c1,c2,n1,n2,ndim)=UT_c1c2(funcname,c1,c2,st)

Unit tests (UT) for sanitazing the format and the consistency of two
arrays of coordinates c1 and c2. Adequately formatted (c1,c2) are 
returned, along with information about their dimensions.

This function is designed to be included in any function that uses 
(c1,c2) as positional/keyword arguments. It handles all relevant tests 
for ensuring that c1,c2 have appropriate an identical second dimension. 
It generates the relevant warning and error messages when needed by 
referring to the name of the caller function.

### Arguments and returns

* funcname : string -- name of the caller function
* c1 : array (n1,ndim1) -- coordinates at n1 locations
* c2 : array (n2,ndim2) -- coordinates at n2 locations
* st : boolean -- if true, last column of c are time instants.
* n1 : scalar -- first dimension of c1
* n2 : scalar -- first dimension of c2
* ndim : scalar -- second dimension of c1 and c2 (with ndim1=ndim2=ndim and ndim>1 if st=true)

The funcname string is used for printing warning and error messages, 
by including for the sake of clarity the name of the caller function, 
but it can be modified as wished as it is only used for that purpose.

If some of the (c1,c2,st) arguments are not relevant, use c1=[], c2=[], st=[] and 
they will be processed accordingly. If some of the returns are not relevant, use
the bare underscore notation (i.e., "_") at the position of the corresponding
returns.

### Dates & authors

* Modified April 15, 2026 -- Created March 28, 2026
* Patrick Bogaert

"""
function UT_c1c2(funcname,c1,c2,st)

    ### Initialize dimensions

    n1=0
    n2=0
    ndim=0

    ### Initialize st if st=[]

    if isempty(st)
        st=false
    end

    ### Get dimensions of c1 and c2

    (c1,n1,ndim1)=UT_c(funcname,c1,st)
    (c2,n2,ndim2)=UT_c(funcname,c2,st)

    ### Check for non compatible second dimension

    if !isempty(c1) && !isempty(c2)
        if ndim1!==ndim2
            @error("$funcname : number of columns in arrays of coordinates must be equal.") 
            return
        else
            ndim=ndim1      # get ndim value when non empty c1 and c2
        end
    end

    ### Get ndim value either from c1 or c2 otherwise

    if (!isempty(c1) && isempty(c2)) 
        ndim=ndim1
    end

    if (isempty(c1) && !isempty(c2))
        ndim=ndim2        
    end

    ### Check for ndim if space-time case

    if !isempty(c1)
        if ndim1==1 && st==true
            @error("$funcname : number of columns for coordinates must be greater than 1 when st=true.")
            return
        end
    end

    if !isempty(c2)
        if ndim2==1 && st==true
            @error("$funcname : number of columns for coordinates must be greater than 1 when st=true.")
            return
        end
    end

    ### Returns 

    return c1,c2,n1,n2,ndim
end
