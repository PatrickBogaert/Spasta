# Utilities : printcount - print a loop counter in the terminal

"""
    printcount(i,n;delay=0,msg="iter",color=:blue)

Print a counter in the terminal that shows the progression inside a loop.

### Arguments and returns

* i : scalar -- current value of the iteration in the loop
* n : scalar -- maximum possible value for i

### Optional arguments

* delay : scalar -- delay after the print (default value is 0)
* msg : string -- message to be printed (default value is "iter")
* color : symbol -- color to be used for the message (default value is :blue)

Due to the properties of the `sleep()` function, the minimum non-null possible value
for delay is 0.001 (i.e., 1 millisecond).

### Examples

* Print a simple counter inside a for loop:
```julia-repl
julia> n=100; 
       for i in 1:n sleep(0.01); printcount(i,n) end
```

* Do the same with other values for delay, message and color:
```julia-repl
julia> n=100; delay=0.01; msg="iteration"; color=:red;
       for i in 1:n printcount(i,n;delay,msg,color) end
```

### Dates & authors

* Modified August 09, 2026 -- Created August 09, 2026
* Patrick Bogaert

"""
function printcount(i,n;delay=0,msg="iter",color=:blue)

    percent=Int.(round(100*(i/n)))
    printstyled("$msg $i/$n ($(percent)%)\r";color)
    sleep(delay)

    return nothing
end