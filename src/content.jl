# Utilities : content - print the content of Spasta.jl as its list of functions

"""
    funcinfo=content()

Display the functions in Spasta.jl as a formatted list organized by themes, 
and return an array of information for all functions.

### Arguments and returns

* funcinfo : array (n,3) -- strings related to the n functions, with :
    * funcinfo[:,1] : theme to which the functions are related
    * funcinfo[:,2] : name of the functions (sorted in alphabetical order)
    * funcinfo[:,3] : short description of the functions' goal

The proper functioning of this function relies on the fact that each function 
is in a distinct *.jl files in the /src folder located at the root of the Spasta 
directory, with the same file name as the function name and with a first line 
in the *.jl file that respects the following syntax :

`# Theme : funcname - short description of funcname's goal on a single line`

### Examples

* For displaying the formatted list of functions (without displaying funcinfo) :

```julia-repl 
julia> content();
```

### Dates & authors

* Modified April 14, 2026 -- Created April 08, 2026
* Patrick Bogaert

"""
function content()

    ### Swith to the right folder (content.jl is in same folder as all other *.jl files)

    contentdir=@__DIR__     # get the path to the "content.jl" function (see also @__FILE__)
    currentdir=pwd()        # store the current path
    cd(contentdir)          # switch to the right folder

    ### Read first line of all files in folder

    filelist=readdir(contentdir)  
    file1stline=[]
    for i in eachindex(filelist)    
        push!(file1stline,readline(filelist[i]))
    end

    ### Get themes, function name and goal as 1st line in file

    functhem=[]
    funcname=[]
    funcgoal=[]
    maxlength=0
    for i in eachindex(filelist) 

        str=file1stline[i]                          # get the ith string
        idx_hash=findfirst(isequal('#'), str)       # get position of "#"
        idx_colu=findfirst(isequal(':'), str)       # get position of ":"
        idx_hyph=findfirst(isequal('-'), str)       # get position of "-"

        cond1=(!isnothing(idx_hash))            # hash, colu and hyphen must be present
        cond2=(!isnothing(idx_colu))
        cond3=(!isnothing(idx_hyph))

        if all([cond1,cond2,cond3])
            cond4=((idx_hash+1)<(idx_colu-1))   # they must be separated by something
            cond5=((idx_colu+1)<(idx_hyph-1))
            cond6=((idx_hyph+1)<length(str))
        else
            cond4=cond5=cond6=false
        end

        if all([cond1,cond2,cond3,cond4,cond5,cond6])
            push!(functhem,strip(str[idx_hash+1:idx_colu-1]))
            push!(funcname,strip(str[idx_colu+1:idx_hyph-1]))
            push!(funcgoal,strip(str[idx_hyph+1:end]))
        else
            push!(functhem,"unknown")       # if no expected information on 1st line
            push!(funcname,filelist[i])     # store simply the full name of the file
            push!(funcgoal,"unknown")
        end
        maxlength=max(maxlength,length(funcname[i]))   # get the maximum length over all names
    end

    ### Sort themes & strings by alphabetical order

    themes=unique(functhem)
    themes=sort(themes)
    funcname=sort(funcname)

    ### Display the file names by themes

    println()
    for i in eachindex(themes)
        printstyled(uppercase(themes[i]),color=:blue)
        println()
        idx=findall(isequal.(functhem,themes[i]))
        funcnamei=funcname[idx]
        funcgoali=funcgoal[idx]
        for j in eachindex(idx)
            difflength=maxlength-length(funcnamei[j])
            blk=repeat(" ",difflength)
            print("   "*funcnamei[j]*blk)
            println(" - ",funcgoali[j])
        end
    end

    ### Switch back to the original folder

    cd(currentdir)

    ### Returns

    funcinfo=[functhem funcname funcgoal] 
    return funcinfo

end