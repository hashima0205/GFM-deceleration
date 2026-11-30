# Compact checks for the publication model and saved A/B/C results.
include("simulation.jl")
include(joinpath(@__DIR__,"../studies/io.jl"))
function main()
    rows=Dict(r["case"]=>r for r in readcases())
    fixture=TOML.parsefile(joinpath(@__DIR__,"checks.toml"));worst=0.;voltage_error=0.
    for sample in fixture["samples"]
        c=load_config(PARAMETERS_FILE,rows[sample["case"]]);s=make_stage(c,sample["stage"])
        y=Float64.(sample["state"]);dy=similar(y);rhs!(dy,y,s,0.)
        worst=max(worst,maximum(abs.(dy-Float64.(sample["rhs"]))))
        voltage_error=max(voltage_error,maximum(abs.(voltages(y,s)-complex.(sample["voltage_real"],sample["voltage_imag"]))))
    end
    # Roundoff varies by BLAS/platform; these are absolute errors in the fixture's native units.
    @assert worst<1e-8 && voltage_error<1e-12
    for case in ["A","B","C"]
        folder=joinpath(ROOT,"studies/time_domain/data",case)
        c=load_config(PARAMETERS_FILE,rows[case]);s=make_stage(c,"post")
        target=vec(readdlm(joinpath(folder,"post_root.csv"),',',Float64))
        ts=Float64[];states=Vector{Float64}[]
        open(`gzip -dc $(joinpath(folder,"observations.csv.gz"))`) do io
            header=split(readline(io),',');positions=Dict(k=>i for (i,k) in enumerate(header))
            for line in eachline(io)
                v=split(line,',');v[positions["stage"]]=="post" || continue
                y=zeros(c.control=="VSM" ? 56 : 52)
                for (j,b) in enumerate(BUS)
                    k=13(j-1);y[k+13]=parse(Float64,v[positions["b$(b)_delta_rad"]])
                    field=c.control=="VSM" ? "nu_pu" : "Pfilter_pu"
                    y[k+12]=parse(Float64,v[positions["b$(b)_$(field)"]])
                end
                push!(ts,parse(Float64,v[positions["t_post_s"]]));push!(states,y)
            end
        end
        actual=classify(ts,states,s,target);saved=readdlm(joinpath(folder,"machines.csv"),',',Any;skipstart=1)
        @assert [m[2] for m in actual]==String.(saved[:,2])
        @assert maximum(abs.([m[3] for m in actual]-Float64.(saved[:,3])))<1e-10
        println("SAVED_CLASSIFICATIONS ",case," ",join([m[2] for m in actual],','))
    end
    println("MODEL_CHECKS_PASSED samples=",length(fixture["samples"])," max_rhs_error=",worst," max_voltage_error=",voltage_error)
end
if abspath(PROGRAM_FILE)==@__FILE__;main();end
