# Stats : loglike - log-likelihood of the parameters for a chosen pdf

"""
    logL=loglike(f,z,argsf...;kwargsf...)

Log-likelihood of the parameters for a chosen probability distribution 
function (pdf) given a sample of values drawn from this pdf.

### Arguments and returns

* f : function -- computes the pdf values for the sample
* z : vector (n) -- sample from a same distribution
* logL : scalar -- log-likelihood using f with (argsf,kwargsf) parameters

The f function must be broadcastable in the sense that f.(z,argsf;kwargsf) 
must yield the expected result.

### Optional arguments

* argsf : named tuple -- positional arguments as parameters for f (see below) (default value is [])
* kwargsf : named tuple -- keywords arguments as parameters for f (see below) (default value is [])

Obviously, argsf and kwargsf cannot both be empty, as they contain the 
parameters of the f distribution for which the log-likelihood is computed.

### Examples

* Compute the log-likelihood of m=0 and v=1 given a random sample from the 
  standard Gaussian distribution (see the `gausspdf()` function for the 
  correspondence with the (argsf,kwargsf) arguments) :
```julia-repl
julia> z=randn(1000); f=gausspdf; logL=loglike(f,z;m=0,v=1)
```

* Plot the log-likelihood for m values ranging from -1 to 1 :
```julia-repl
julia> mvec=(-1:0.1:1); logLvec=[]; 
       for i in eachindex(mvec) push!(logLvec,loglike(f,z;m=mvec[i],v=1)) end; 
       using Plots; h=plot(mvec,logLvec); display(h);
```

### Dates & authors

* Modified April 14, 2026 -- Created April 13, 2026
* Patrick Bogaert

"""
function loglike(f,z,argsf...;kwargsf...)

    pdf=f.(z,argsf...;kwargsf...)
    logL=sum(log.(pdf))

    return logL
end
