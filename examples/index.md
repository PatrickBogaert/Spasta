<img src="../images/logo&text.png" width=400px>

---

# [&uarr;](../README.md) Spasta.jl - Examples

All functions included in **Spasta.jl** are documented, with extensive descriptions of their arguments and returns, along with some brief examples of use. However, when it comes to processing datasets, it is more beneficial to illustrative the combined use of these functions. For that reason, simplified real case studies are provided here below for few selected topics. They are organized in a logical way and with an increasing level of complexity. The topics are:

* Exploratory data analysis ([example 1](./example1.md))
* Spatial prediction: heuristic methods ([example 2](./example2.md)) 
* Spatial dependence estimation and modeling ([example 3](./example3.md)) 
* Spatial prediction: optimal stochastic methods ([example 4](./example4.md)) 
* Stochastic simulations ([example 5](./example5.md))
* Spatial prediction: measurement errors ([example 6](./example6.md))
* Spatial prediction: Bayesian data fusion ([example 7](./example7.md))

As **Spasta.jl** includes more than a hundred of functions, it is not possible to use them all in these examples. What is presented here is instead a selection of the most representative ones. This should help users to feel at ease using **Spasta.jl** and to become more proficient when conducting their own data processing. Only 2D spatial data will be processed in these examples.

For the sake of simplicity, all examples are provided as commented blocks of commands, where each block can be copied and paste in the interactive command-line REPL. To do so, just copy a block of commands that appears after each `julia>` prompt, and see the corresponding results and figures that are generated when they are executed. If needed, all block of commands related to a same example can be automatically handled. E.g., 
```julia
julia> codeblocks("../examples/example1.md")
```
will execute and print in a non-interactive way all the commands exactly as they are presented in [example 1](./example1.md).

Running the above examples requires that **Spasta.jl** is correctly installed. See the [Getting started](../README.md#getting-started) section for more details. These examples also rely on few [datasets](../datasets/index.md) that have been included. Depending on the operating system and the location where **Spasta.jl** has been installed in the file system, the path to the corresponding files will vary. The `datasetpath()` function can be used to get these paths. E.g., for the Wolfcamp aquifer CSV file, typing
```julia
julia> filepath=datasetpath("WolfcampAquifer.csv")
```
yields a `filepath` string that can now be used for loading the data with
```julia
julia> (df,M,head)=csv2cleandata(filepath);
```
This is the method used for loading the various datasets that are processed in the examples.
