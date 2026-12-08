# Utilities : codeblocks - parse blocks of code contained in a file

""" 
    codeblocks(filename;starstr="julia> ",endstr="```",relpath=true,runcode=true,verb=true)

Parse all blocks of code that are contained in a file

### Arguments and returns

* filename : string -- name of the file (including the file extension)

### Optional arguments

* startstr: string -- beginning of a code block (default value is "julia> ")
* endstr: string -- end of a code block (default value is "```")
* relpath: boolean -- if true, relative filename path is based on Spasta.jl (default value is true)
* runcode: boolean -- if true, run the code blocks (default value is true)
* verb: boolean -- verbose mode; if true, print the code blocks (default value is true)

By default, a relative filename path is relative to the directory where 
Spaspa.jl is located. Type `spastapath()` for printing it. If relpath=false, 
then the relative filename path is relative to the current working directory. 
Type `pwd()` for printing it. For an absolute path, the relpath value has no 
effect.

### Examples

* For running and printing the code blocks included as examples in the docstring 
  for the `cdfinv()` function (again with a filename path relative to the Spasta.jl 
  directory):
```julia-repl
julia> codeblocks("cdfinv.jl")
```

* For running and printing the code blocks included in the `example1.md` file 
  (with a filename path relative to the Spasta.jl directory):
```julia-repl
julia> filepath=examplepath("example1.md"); codeblocks(filepath)
```

### Dates & authors

* Modified December 01, 2026 -- Created August 19, 2026
* Patrick Bogaert

""" 
function codeblocks(filename;startstr="julia> ",endstr="```",relpath=true,runcode=true,verb=true)

    ### store the current path

    currentdir=pwd()            

    ### Switch to the right folder (codeblocks.jl is in the same folder as Spasta.jl module)

    if relpath==true
        contentdir=@__DIR__     # get the path to the "codeblocks.jl" function
        cd(contentdir)          # switch to the right folder
    end

    ### Load the file content as a string

    f=open(filename,"r")    # get the file content in a single string
    str=read(f,String)
    close(f)

    ### Switch back to the original folder

    cd(currentdir)

    ### Parse the code blocks

    flag=1
    while flag==1                     

        idx1=findfirst(startstr,str)  # find first occurrence of start string
        if isnothing(idx1)              
            flag=0                    # stop if no occurrence of start string
        else
            idx1=idx1[end]+1                            # get absolute position of code start
            idx2=findfirst(endstr,str[idx1:end])        # get relative position of code stop
            idx2=idx1+idx2[1]-2                         # get absolute position of code stop
            substr=str[idx1:idx2]                       # extract substring for code block

            if verb==true
                codestr=startstr * substr *"\n"         # build string for printing code block
                printstyled(codestr;color=:magenta)     # print styled code block
            end

            if runcode==true
                eval(Meta.parse("begin $substr end"))   # parse and eval multiline substring
            end

            str=str[idx2+1:end]                         # delete string content up to stop string
        end
    end

    return nothing
end