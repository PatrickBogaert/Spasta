# Stats : lincc - Lin's concordance correlation coefficient

"""
    rlin=lincc(z1,z2)

Compute the Lin's concordance correlation coefficient for pairs of values, 
where the uncorrected (biased) estimates for the means, variances and covariance 
are used. See [1,2] for more information.

### Arguments and returns

* z1 : vector (n) -- sample values from a 1st distribution
* z2 : vector (n) -- sample values from a 2nd distribution
* rlin : scalar -- Lin's coefficient (with rlin in [-1,1])

### Examples

* Compare the Pearson's and Lin's correlations:
```julia-repl
julia> n=50; b=1.5; 
       z1=randn(n); z2=b*z1+randn(n)/5;
       r_pearson=cor(z1,z2); r_lin=lincc(z1,z2);
       display([r_pearson r_lin]);
       using Plots; h=scatter(z1,z2,label=false); 
       plot!(h,[-4,4],[-4,4]; linestyle=:dash,label="1:1 line");
       plot!(h,aspect_ratio=:equal;)
       display(h);
``` 

### References

* [1] Lin, L.I-K. A concordance correlation coefficient to evaluate reproducibility. Biometrics, Vol. 45, No. 1, pp. 255-268, 1989.
* [2] Lin, L.I-K. A Note on the concordance correlation Coefficient. Biometrics, Vol. 56, No. 1, pp. 324-325, 2000.

### Dates & authors

* Modified April 05, 2026 -- Created April 05, 2026
* Patrick Bogaert

"""
function lincc(z1,z2)

    ### Do unit tests and get dimensions

    (z1,n1)=UT_z("lincc",z1)
    (z2,n2)=UT_z("lincc",z2)

    if n1!==n2
        @error("lincc : vectors must have the same length.")
        return
    else
        n=n1
        if n<2
            @error("lincc : vectors must have at least two elements.")
            return
        end
    end

    ### Compute required statistics

    m1=mean(z1)
    m2=mean(z2)
    var1=var(z1;corrected=false)
    var2=var(z2;corrected=false)
    cov12=cov(z1,z2;corrected=false)

    ### Compute Lin's coefficient

    rlin=2*cov12/(var1+var2+(m1-m2)^2)

    return rlin
end