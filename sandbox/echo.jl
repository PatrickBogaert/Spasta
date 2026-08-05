"""
    echo(str;seq=true)

Echo in the REPL a set of commands that are stored in a (multiline) string.
Each line of commands is both displayed in the REPL and executed.

A multiline string is split into a Vector of strings based on the newline 
(\\n) delimiter. Empty lines are automatically stripped out.

Do note that composite commands (if, for, while, etc.) are accepted as long 
as they are on a single line.

### Arguments and returns

* str : (multiline) string -- command(s) to be displayed and executed in the REPL

### Optional Arguments

* seq : Boolean -- equal to true if each line needs to be executed before processing the next one (default value is true)

### Examples

* Display and execute successively commands that are stored in separate single line strings :

```julia-repl
julia> echo("a=1"); echo("b=2"); echo("println(a+b)");echo("println(a-b)")
```
* Same as above with multiple commands in a sligne line string

```julia-repl
julia> echo("a=1; b=2; println(a+b); println(a-b)")
```

* Same as above with commands stored in a single multiline string :

```julia-repl
julia> echo(\"""
           a=1
           b=2
           println(a+b)
           println(a-b)
        \""")
```

* Display first all commands and execute them all afterwards :

```julia-repl
julia> echo(\"""
           a=1 
           b=2
           println(a+b)
           println(a-b)
        \""";seq=false)
```

### Dates & authors

* Modified July 06 24, 2026 -- Created July 06, 2026
* Patrick Bogaert

"""
function echo(str;seq=true)

    str=split(str,"\n")         # split the string in a vector of string (one string per line)
    str=str[.!isempty.(str)]    # remove possible empty strings
    n=length(str)               # get the length of the vector

    expvec=Vector{Any}(undef,n)                           
    for i in 1:n
        expvec[i]=Meta.parse(str[i])    # convert each str element to an expression
    end

    if seq==true               
        for i in 1:n                # loop over the expressions
            eval(println(str[i]))       # print each expression in the REPL
            eval(expvec[i])             # evaluate each expression
        end   
    else
        for i in 1:n                # loop over the expressions
            eval(println(str[i]))       # print each expression in the REPL
        end
        for i in 1:n                # loop again over the expressions
            eval(expvec[i])             # evaluate each expression
        end
    end

    return nothing
end