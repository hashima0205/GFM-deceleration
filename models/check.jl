# Compact checks for the publication model equations and network voltages.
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
    println("MODEL_CHECKS_PASSED samples=",length(fixture["samples"])," max_rhs_error=",worst," max_voltage_error=",voltage_error)
end
if abspath(PROGRAM_FILE)==@__FILE__;main();end
