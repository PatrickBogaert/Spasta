# Simulation : randsobol - draw Sobol quasi-random sequences on the unit hypercube

"""
    r=randsobol(n,ndim)

Draw a Sobol quasi-random sequence over the unit hypercube [0,1]^ndim. This 
function is a frontend for the use of the Sobol.jl package [1], with weak 
restrictions on the values for n and ndim [2,3].

### Arguments and returns

* n : scalar -- length of the random sequence (ideally n<2^32 - 1)
* ndim : scalar -- dimension of the unit hypercube (with 1<=ndim<21201)
* r : array (n by ndim) -- Sobol sequence (each line is a location in the hypercube)

### Examples

* Build a Sobol sequence of 1000 points over the unit square:
```julia-repl
julia> n=1000; ndim=2; r=randsobol(n,ndim);
       using Plots; h=scatter(r[:,1],r[:,2];label=false); display(h);
```

### References

* [1] Johnson, S.G. The Sobol module for Julia. GitHub, https://juliapackages.com/p/sobol.
* [2] Bratley, B. and Fox, B.L. Algorithm 659: Implementing Sobol's quasirandom sequence 
     generator. ACM Transactions on Mathematical Software, Vol. 14, No. 1, pp. 88-100, 1988.
* [3] Joe, S. and Kuo, F.Y. Remark on algorithm 659: Implementing Sobol's quasirandom sequence 
      generator, ACM Transactions on Mathematical Software, Vol. 29, No. 1, pp. 49-57, 2003.

### Dates & authors

* Modified August 29, 2026 -- Created August 29, 2026
* Steven G. Johnson for the Sobol.jl module

"""
function randsobol(n,ndim)

    ### Chek inputs

    if n>2^32-1
        @warn("randsobol : sequences longer than 2^32-1 are padded with pseudo-random numbers.")
    end

    if ndim<1 || ndim>=21201
        @error("randsobol : dimension must be in [1,21201).")
        return
    end

    ### Initialise sequence (using Sobol.jl package)

    s=SobolSeq(ndim)

    ### Generate sequence (using Sobol.jl package)

    r=Array{Float64}(undef,ndim,n)
    for i in 1:n 
        r[:,i]=next!(s)
    end

    ### Get the right output for the function

    r=r'

    return r
end