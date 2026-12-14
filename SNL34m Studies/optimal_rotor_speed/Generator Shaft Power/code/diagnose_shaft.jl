# Run this script in a separate Julia process. No solver files are edited.
p = joinpath(@__DIR__, "mechanical_sweep.jl")
include_string(Main, first(split(read(p,String), "# Independent controller targets")), p)
out = joinpath(@__DIR__, "../results/diagnosis_37.5")
if ARGS == ["baseline"]
    run_case("baseline","DMS","ROM",ROTOR_CLEARANCE_M,out; RPM=37.5,duration_s=300.0)
elseif ARGS == ["startup"]
    # Isolate initial speed mismatch from the absence of initial shaft torque.
    src = read(joinpath(dirname(pathof(OWENS)), "runtime/Unsteady.jl"),String)
    fn = match(r"(?ms)^function allocate_topside\(.*?^end$",src).match
    @assert occursin("gb_s = 0",fn) && occursin("gbDot_s = 0",fn)
    Core.eval(OWENS, :(const diag_twist = Ref(0.0)))
    Base.include_string(OWENS, replace(fn,"gb_s = 0"=>"gb_s = -diag_twist[]",
        "gbDot_s = 0"=>"gbDot_s = inputs.OmegaInit; println(\"Diagnostic state: \",gb_s,\" \",gbDot_s)"))
    for (name,twist) in [("matched_speed",0.0),
                         ("matched_speed_preload",(10.62992345720471*37.5-320.1533668398164)*1000/10000)]
        OWENS.diag_twist[] = twist
        Base.invokelatest(run_case,"baseline","DMS","ROM",ROTOR_CLEARANCE_M,joinpath(out,name);RPM=37.5,duration_s=10.0)
        values = DelimitedFiles.readdlm(joinpath(out,name,"baseline.csv"),',',skipstart=1)
        @assert values[1,9] > -50.0
    end
else
    error("Choose baseline or startup")
end
