# Generate a regular initial-state section and physical fault trajectories.
include(joinpath(@__DIR__, "../../models/simulation.jl"))
include(joinpath(@__DIR__, "../study_io.jl"))
using Base.Threads
const BASIN_SETTINGS = TOML.parsefile(joinpath(@__DIR__, "settings.toml"))

function coordinates(y, s)
    theta = sum(y[stateindices(:angle; remote=true)]) / length(REMOTE)
    frequency = sum(internal_frequency(y, s.config, j) for (j,b) in enumerate(BUS) if b in REMOTE) / length(REMOTE)
    theta, frequency
end

# Preserve the equilibrium offsets within the remote group; freeze all other states initially.
function frozen_section(target, s, theta, df)
    y = copy(target)
    shift = theta - coordinates(target, s)[1]
    for (j,b) in enumerate(BUS)
        b in REMOTE || continue
        k = 13(j-1)
        y[k+13] += shift
        y[k+12] = s.config.control == "VSM" ? df/frequency_base(s.config) :
                   s.config.machines[j].Pset - df/(frequency_base(s.config)*s.config.mp)
    end
    y
end

function classify(t, u, s, target, rules=BASIN_SETTINGS["classification"])
    tail = findall(t .>= t[end] - min(rules["tail_max_s"], t[end]/rules["tail_divisor"]))
    interp(v,q) = begin
        i = clamp(searchsortedlast(t,q), 1, length(t)-1)
        v[i] + (v[i+1]-v[i])*(q-t[i])/(t[i+1]-t[i])
    end
    labels = String[]
    for (j,b) in enumerate(BUS)
        k = 13(j-1)
        angle = [x[k+13] for x in u]
        df = [internal_frequency(x,s.config,j) for x in u]
        shift = angle .- angle[1]
        turns = shift[end]/(2pi)
        err = abs(atan(sin(angle[end]-target[k+13]), cos(angle[end]-target[k+13])))
        width = maximum(angle[tail]) - minimum(angle[tail])
        windows = diff([interp(angle,q) for q in range(rules["running_tail_start"]*t[end], t[end]; length=rules["running_windows"]+1)])/(2pi)
        label = if maximum(abs.(df[tail])) < rules["recovery_df_Hz"] &&
                   err < rules["recovery_phase_rad"] && width < rules["recovery_width_rad"]
            "recovery" # Includes recovery after a phase slip.
        elseif turns < -rules["running_min_turns"] && maximum(windows) < -rules["running_window_turns"] &&
               sum(windows)/((1-rules["running_tail_start"])*t[end]) < -rules["running_rate_turns_per_s"]
            "negative_running"
        elseif turns > rules["running_min_turns"] && minimum(windows) > rules["running_window_turns"] &&
               sum(windows)/((1-rules["running_tail_start"])*t[end]) > rules["running_rate_turns_per_s"]
            "positive_running"
        else
            "unresolved"
        end
        push!(labels,label)
    end
    labels
end
aggregate_label(labels) = all(==("recovery"),labels) ? "recovery" :
    "negative_running" in labels ? "negative_running" :
    "positive_running" in labels ? "positive_running" : "unresolved"

# Continue the same state only if the first observation horizon is inconclusive.
# The full time history is retained for classification over the complete observation interval.
function evolve(initial, stage, target, settings; step)
    started = time()
    sol = solvepart(initial,stage,0.,settings["horizon_s"]; strict=settings["strict"],step)
    t, u = collect(sol.t), collect(sol.u)
    ok = string(sol.retcode) == "Success"
    labels = ok ? classify(t,u,stage,target,settings["classification"]) : fill("numerical_failure",length(BUS))
    label = ok ? aggregate_label(labels) : "numerical_failure"
    extended = false
    if label == "unresolved" && settings["max_horizon_s"] > t[end]
        extended = true
        sol = solvepart(u[end],stage,t[end],settings["max_horizon_s"]; strict=settings["strict"],step)
        append!(t,sol.t[2:end]); append!(u,sol.u[2:end])
        ok = string(sol.retcode) == "Success"
        labels = ok ? classify(t,u,stage,target,settings["classification"]) : fill("numerical_failure",length(BUS))
        label = ok ? aggregate_label(labels) : "numerical_failure"
    end
    (;t,u,label,labels,extended,retcode=string(sol.retcode),runtime=time()-started)
end

# Recompute roots for the CURRENT parameters, independently of saved time-domain results.
function equilibria(c, row, dir)
    seeds = get(STUDY["seeds"],row["case"],STUDY["seeds"]["main"])
    roots = Dict{String,Vector{Float64}}()
    records = []
    for name in ("pre","post")
        stage = make_stage(c,name)
        seed = vec(readdlm(joinpath(ROOT,seeds[name]),',',Float64))
        y,residual = equilibrium(legacy_to_native(seed,c),stage)
        residual < 1e-8 || error("$name equilibrium residual: $residual")
        eigenvalue = maximum(real.(spectrum(y,stage)))
        eigenvalue < 0 || error("$name equilibrium is not stable: $eigenvalue")
        roots[name] = y
        writedlm(joinpath(dir,"$(name)_root.csv"),y,',')
        push!(records,(name,coordinates(y,stage)...,residual,eigenvalue))
    end
    writecsv(joinpath(dir,"roots.csv"),["stage","angle_rad","frequency_deviation_hz","residual","max_real_eigenvalue"],records)
    roots["pre"],roots["post"]
end

function section_grid(c, target, settings, dir)
    grid = settings["grid"]
    angles = collect(range(grid["angle_min_rad"],grid["angle_max_rad"]; length=grid["angle_cells"]+1))
    frequencies = collect(range(grid["frequency_min_hz"],grid["frequency_max_hz"]; length=grid["frequency_cells"]+1))
    jobs = [(i,j) for j in 1:length(frequencies)-1 for i in 1:length(angles)-1]
    stage = make_stage(c,"post")
    header = vcat(["angle_index","frequency_index","angle_rad","frequency_deviation_hz",
                   "angle_lower_rad","angle_upper_rad","frequency_lower_hz","frequency_upper_hz",
                   "classification","horizon_s","extended","retcode","runtime_s"],
                  ["b$(b)_classification" for b in BUS],
                  ["initial_x$i" for i in eachindex(target)],["final_x$i" for i in eachindex(target)])
    results = Vector{Any}(undef,length(jobs))
    completed = Atomic{Int}(0)
    output_lock = ReentrantLock()
    started = time()
    # Flush every completed cell, so interrupted exploratory runs retain their results.
    path = joinpath(dir,"section.csv")
    open(path,"w") do io
        println(io,join(header,',')); flush(io)
        Threads.@threads :dynamic for k in eachindex(jobs)
            i,j = jobs[k]
            theta = (angles[i]+angles[i+1])/2
            df = (frequencies[j]+frequencies[j+1])/2
            initial = frozen_section(target,stage,theta,df)
            result = evolve(initial,stage,target,settings; step=settings["section_save_s"])
            record = (i,j,theta,df,angles[i],angles[i+1],frequencies[j],frequencies[j+1],
                      result.label,result.t[end],result.extended,result.retcode,result.runtime,
                      result.labels...,initial...,result.u[end]...)
            results[k] = record
            lock(output_lock) do
                println(io,join(record,',')); flush(io)
                done = atomic_add!(completed,1)+1
                if done % max(1,length(jobs)÷20) == 0 || done == length(jobs)
                    println("GRID $done/$(length(jobs)) wall_s=$(round(time()-started;digits=1)) last=$(result.label)")
                    flush(stdout)
                end
            end
        end
    end
    writecsv(path,header,results) # Stable row order after successful completion.
    counts = Dict(label=>count(r->r[9]==label,results) for label in unique(r[9] for r in results))
    println("GRID_DONE wall_s=$(time()-started) counts=$counts"); flush(stdout)
end

function trajectories(base, initial, target, settings, dir)
    records = []
    for duration in settings["fault_durations_s"]
        c = Config(base.control,base.mp,base.taup,base.H,base.D1,base.D2,base.wd,base.machines,
                   base.lines,base.G,base.B,settings["fault_conductance_pu"],base.fault_on,base.fault_on+duration)
        faultstage,poststage = make_stage(c,"fault"),make_stage(c,"post")
        started = time()
        fault = solvepart(initial,faultstage,0.,duration; strict=settings["strict"],step=STUDY["solver"]["fault_save_s"])
        string(fault.retcode) == "Success" || error("Fault trajectory failed: $(fault.retcode)")
        post = evolve(fault.u[end],poststage,target,settings; step=STUDY["solver"]["post_save_s"])
        lines = []
        for (name,times,states,offset,system) in [("fault",fault.t,fault.u,-duration,faultstage),
                                                ("post",post.t,post.u,0.,poststage)]
            for (t,y) in zip(times,states)
                push!(lines,(duration,c.faultG,t+offset,name,coordinates(y,system)...,
                             y[stateindices(:angle)]...,[internal_frequency(y,c,j) for j in eachindex(BUS)]...))
            end
        end
        filename = "trajectory_$(duration).csv"
        writecsv(joinpath(dir,filename),vcat(["duration_s","fault_G_pu","t_post_s","stage","theta_rad","df_Hz"],
            ["b$(b)_delta_rad" for b in BUS],["b$(b)_df_Hz" for b in BUS]),lines)
        push!(records,(filename,duration,c.faultG,post.t[end],post.label,post.retcode,time()-started,post.labels...))
        println("TRAJECTORY duration=$duration classification=$(post.label) wall_s=$(time()-started)"); flush(stdout)
    end
    writecsv(joinpath(dir,"trajectories.csv"),vcat(["filename","duration_s","fault_G_pu","horizon_s","classification","retcode","runtime_s"],
             ["b$(b)_classification" for b in BUS]),records)
end

function run_settings(preset)
    settings = deepcopy(BASIN_SETTINGS)
    paper = pop!(settings, "paper")
    if preset == "paper"
        merge!(settings["grid"], pop!(paper, "grid"))
        merge!(settings, paper)
    elseif preset != "default"
        error("Use --preset default or paper")
    end
    settings
end

function section_config(base, settings)
    haskey(settings, "physical") || return base
    physical = settings["physical"]
    y3, load_G = physical["L3_admittance_pu"], physical["load_G_pu"]
    isfinite(y3) && y3 > 0 || error("L3 admittance must be positive and finite")
    isfinite(load_G) && load_G >= 0 || error("Load conductance must be nonnegative and finite")
    lines = copy(base.lines)
    # Scale resistance and reactance together to preserve the impedance angle.
    lines[3,:] .*= inv(y3 * hypot(lines[3,1], lines[3,2]))
    Config(base.control, base.mp, base.taup, base.H, base.D1, base.D2, base.wd, base.machines,
           lines, load_G, base.B, base.faultG, base.fault_on, base.clearing)
end

function main(args=ARGS)
    allowed = ("--preset", "--case", "--mode", "--data", "--horizon", "--max-horizon", "--nx", "--ny")
    options = Dict{String,String}()
    for i in 1:2:length(args)
        flag = args[i]
        flag in allowed || error("Unknown argument $flag; use $(join(allowed, ", "))")
        i < length(args) || error("Missing value for $flag")
        options[flag] = args[i+1]
    end
    preset = get(options, "--preset", "default")
    settings = run_settings(preset)
    selection = split(get(options, "--case", settings["case"]), ',')
    mode = get(options, "--mode", "all")
    default_output = joinpath(@__DIR__, preset == "paper" ? "data_paper" : "data")
    output = abspath(get(options, "--data", default_output))
    grid = settings["grid"]
    for (flag, table, key, value_type) in (
        ("--horizon", settings, "horizon_s", Float64),
        ("--max-horizon", settings, "max_horizon_s", Float64),
        ("--nx", grid, "angle_cells", Int),
        ("--ny", grid, "frequency_cells", Int),
    )
        haskey(options, flag) && (table[key] = parse(value_type, options[flag]))
    end

    mode in ("all","section","trajectories") || error("Use --mode all, section or trajectories")
    0 < settings["horizon_s"] <= settings["max_horizon_s"] || error("Require 0 < horizon <= max-horizon")
    settings["section_save_s"] > 0 || error("section_save_s must be positive")
    all(grid[k] >= 1 for k in ("angle_cells","frequency_cells")) || error("Grid dimensions must be positive")
    grid["angle_min_rad"] < grid["angle_max_rad"] || error("Invalid angle bounds")
    grid["frequency_min_hz"] < grid["frequency_max_hz"] || error("Invalid frequency bounds")
    all(d->isfinite(d) && d>0,settings["fault_durations_s"]) || error("Fault durations must be positive and finite")
    length(unique(settings["fault_durations_s"])) == length(settings["fault_durations_s"]) || error("Duplicate fault durations")
    rows = readcases()
    issubset(Set(selection),Set(r["case"] for r in rows)) || error("Unknown case")
    BLAS.set_num_threads(1)
    for row in rows
        row["case"] in selection || continue
        dir = joinpath(output,row["case"])
        c = section_config(load_config(PARAMETERS_FILE, row), settings)
        prepare_output(dir,row; kind="basin",section="studies/basin/settings.toml",
                       options=Dict("mode"=>mode,"preset"=>preset,"effective_settings"=>settings))
        initial,target = equilibria(c,row,dir)
        # Compile the common solver before starting threaded cell calculations.
        warmup = @elapsed solvepart(target,make_stage(c,"post"),0.,.01; strict=settings["strict"],step=.01)
        println("BASIN_START case=$(row["case"]) cells=$(grid["angle_cells"]*grid["frequency_cells"]) threads=$(nthreads()) warmup_s=$warmup")
        flush(stdout)
        mode in ("all","section") && section_grid(c,target,settings,dir)
        mode in ("all","trajectories") && trajectories(c,initial,target,settings,dir)
    end
end
if abspath(PROGRAM_FILE) == @__FILE__; main(); end
