# Minimal I/O shared by the two studies; numerical routines live in models/.
const ROOT=normpath(joinpath(@__DIR__,".."))
const CASES_FILE=joinpath(ROOT,"studies/time_domain/cases.csv")
const PARAMETERS_FILE=joinpath(ROOT,"models/parameters.toml")
function readcases(file=CASES_FILE)
    lines=readlines(file);headers=split(lines[1],',')
    [Dict(String(k)=>String(v) for (k,v) in zip(headers,split(l,','))) for l in lines[2:end] if !isempty(strip(l))]
end
function writecsv(path,header,rows)
    open(path,"w") do io
        println(io,join(header,','));for row in rows;println(io,join(row,','));end
    end
end
compress(path)=run(`gzip -f $path`)
function prepare_output(dir,row;kind,section=nothing,options=Dict())
    destination=abspath(dir)
    protected=[joinpath(ROOT,"models"),joinpath(ROOT,"docs"),
               joinpath(ROOT,"studies/time_domain/figures"),joinpath(ROOT,"studies/basin/figures")]
    any(p->destination==p || startswith(destination,p*"/"),protected) && error("Choose a numerical data directory: $dir")
    isdir(dir) && !isempty(readdir(dir)) && error("Data exist: $dir. Choose another --data directory.")
    mkpath(dir)
    record=Dict("kind"=>kind,"case"=>row,"options"=>options,
                "config_text"=>read(PARAMETERS_FILE,String),
                "study_text"=>read(joinpath(ROOT,"models/settings.toml"),String))
    section===nothing || (record["section_text"]=read(joinpath(ROOT,section),String))
    open(joinpath(dir,"run_record.toml"),"w") do io;TOML.print(io,record);end
end
