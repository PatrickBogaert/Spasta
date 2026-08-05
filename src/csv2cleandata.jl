# Utilities : csv2cleandata - read a csv file with replacement of missing-equivalent elements

""" 
    (df,M,head)=csv2cleandata(filepath;missingstring=nothing)

Read a comma-separated values (csv) file and replace all missing-equivalent 
elements with the Julia "missing" element. 

This function requires the `CSV.read` and `Matrix` functions from the CSV.jl 
and DataFrames.jl packages, respectively. Do refer to them too for handling
more elaborate cases when processing csv files.

### Arguments and returns

* filepath : string -- full path for the csv file (this is system-dependent)
* missingtring : string/vector -- string(s) with the element(s) to be replaced (see below)
* df : data frame -- content of the csv file as read using `CSV.read`
* M : matrix -- converted content of df using `Matrix`
* head : vector -- strings with names of the columns in the csv file

The missingstring argument can contain (an arbitrary number of) arbitrary strings, 
but the following ones are likely to be the most useful :
* `missingstring="NA"` : replace all Not Available's (NA's) 
* `missingstring="NaN"` : replace all Not-a-Number's (NaN's)
* `missingstring=""` : replace all empty cells (i.e., sequences ",," in the csv file)
* `missingstring="-9999"` : replace all occurrences of the -9999 number

### Examples

* For the path, typically `filepath="C:\\\\Users\\\\myname\\\\myfolder\\\\myfile.csv"` 
  on a Windows OS, and `filepath="/home/myname/myfolder/myfile.csv"` on a Linux OS.
* For combining replacements : e.g., `missingstring=["NA","NaN","","-9999"]`.

### Dates & authors

* Modified June 23, 2026 -- Created April 07, 2026
* Patrick Bogaert

""" 
function csv2cleandata(filepath;missingstring=nothing)

    df=CSV.read(filepath,DataFrame;missingstring)
    M=Matrix(df)
    head=String.(names(df))

    return df,M,head
end