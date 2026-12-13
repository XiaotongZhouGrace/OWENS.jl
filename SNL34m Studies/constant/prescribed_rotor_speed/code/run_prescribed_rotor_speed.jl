import DelimitedFiles
import FLOWMath
import OWENS
import OWENSAero

"""
Select and configure DMS, AC, or AeroDyn/OLAF for the SNL34m study.
Provide the load callback and convert solver-specific outputs to rotor torque and power.
"""
module AerodynamicModels

    const OPTIONS = ("DMS", "AC", "OLAF")

    """
    Write an AeroDyn copy of the Sandia airfoil tables with matching coefficients
    at -180 and +180 degrees. Interpolate across the periodic boundary and preserve
    the interior rows.
    """
    function write_periodic_sandia_polar(source, destination)
        lines = readlines(source)
        for header in findall(line -> occursin(r"^\s*\d+\s+NumAlf\b", line), lines)
            count = parse(Int, first(split(lines[header])))
            first_row = findnext(line -> occursin(r"^\s*[-+]?\d", line), lines, header + 1)
            last_row = first_row + count - 1
            low = parse.(Float64, split(lines[first_row]))
            high = parse.(Float64, split(lines[last_row]))
            @assert length(low) == length(high) == 4
            @assert low[1] < -180.0 && high[1] > 180.0
            left_angle = low[1] + 360.0
            fraction = (180.0 - left_angle) / (high[1] - left_angle)
            endpoint = join(low[2:end] .+ fraction .* (high[2:end] .- low[2:end]), ' ')
            lines[first_row] = "-180.0 $endpoint"
            lines[last_row] = "180.0 $endpoint"
        end
        write(destination, join(lines, '\n') * "\n")
    end

    """
    Return the OWENS model name, input directory, and AeroDyn output root.
    For OLAF, stage the corrected airfoils in the case directory.
    """
    function prepare(model, path, output_dir)
        model in OPTIONS || throw(ArgumentError("Unknown aerodynamic model: $model"))
        if model != "OLAF"
            return (model=model, use_aerodyn=false, setup_dir=path, adi_rootname=nothing)
        end
        setup_dir = mktempdir(output_dir; prefix="aerodyn-", cleanup=false)
        stock_polars = joinpath(path, "airfoils")
        run_polars = joinpath(setup_dir, "airfoils")
        archived_polars = joinpath(@__DIR__, "airfoil_inputs")
        cp(stock_polars, run_polars)
        cp(joinpath(archived_polars, "NACA_0021.dat"), joinpath(run_polars, "NACA_0021.dat"); force=true)
        write_periodic_sandia_polar(joinpath(archived_polars, "Sandia_001850.dat"),
                                    joinpath(run_polars, "Sandia_001850.dat"))
        @assert read(joinpath(stock_polars, "SNL_0018_50.dat")) ==
                read(joinpath(stock_polars, "Sandia_001850.dat"))
        cp(joinpath(run_polars, "Sandia_001850.dat"),
           joinpath(run_polars, "SNL_0018_50.dat"); force=true)
        mkpath(joinpath(setup_dir, "vtk-ADI"))
        adi_rootname = joinpath(setup_dir, "SNL34m")
        return (model="AD", use_aerodyn=true, setup_dir=setup_dir, adi_rootname=adi_rootname)
    end

    """
    Return the load callback and a torque buffer. For DMS and AC, capture the
    whole-rotor moment from aerodynamic DOF 6 before structural constraints are
    applied. Keep the latest coupling evaluation at each time step.
    """
    function load_callback(aeroForces, use_aerodyn, numTS, delta_t)
        rotor_moment_Nm = fill(NaN, numTS)
        use_aerodyn && return (aeroForces, rotor_moment_Nm)
        function record_aero_loads(time, azimuth)
            aero_outputs = aeroForces(time, azimuth)
            loads, dofs = aero_outputs
            @assert dofs[6] == 6
            step = round(Int, time / delta_t) + 1
            rotor_moment_Nm[step] = loads[6]
            return aero_outputs
        end
        return record_aero_loads, rotor_moment_Nm
    end

    """
    Read rotor aerodynamic power in kW from the final AeroDyn evaluation at
    each requested time step. Check the output units and return the native rotor speed.
    """
    function read_aerodyn_power(outfile, solver_times, dt)
        lines = readlines(outfile)
        header = findfirst(line -> startswith(strip(line), "Time") && occursin("RtAeroPwr", line), lines)
        isnothing(header) && error("AeroDyn report missing RtAeroPwr: $outfile")
        labels = split(lines[header])
        power_column = findfirst(==("RtAeroPwr"), labels)
        speed_column = findfirst(==("RtSpeed"), labels)
        @assert labels[1] == "Time" && !isnothing(power_column) && !isnothing(speed_column)
        @assert split(lines[header + 1])[power_column] == "(W)"
        output_by_step = Dict{Int,Tuple{Float64,Float64}}()
        for line in lines[(header + 2):end]
            fields = split(line)
            length(fields) == length(labels) || continue
            time = tryparse(Float64, fields[1])
            power = tryparse(Float64, fields[power_column])
            native_rpm = tryparse(Float64, fields[speed_column])
            isnothing(time) && continue
            step = round(Int, time / dt)
            ismissing_sample = isnothing(power) || isnothing(native_rpm)
            if step >= 0 && isapprox(time, step * dt; atol=1e-5, rtol=0)
                output_by_step[step] = ismissing_sample ? (NaN, NaN) : (power, native_rpm)
            end
        end
        rows = [output_by_step[round(Int, time / dt)] for time in solver_times]
        @assert all(row -> all(isfinite, row), rows)
        return first.(rows) ./ 1000, last.(rows)
    end

    """
    Return rotor torque in kN m and power in kW. Use the AeroDyn power channel
    for OLAF and the captured rotor moment for DMS and AC.
    """
    function rotor_outputs(use_aerodyn, adi_rootname, solver_times, speed, rotor_moment_Nm, delta_t, RPM)
        if use_aerodyn
            aerodynamic_power_kW, aero_rpm = read_aerodyn_power(adi_rootname * ".out", solver_times, delta_t)
            @assert all(rpm -> isapprox(rpm, RPM; atol=1e-4), aero_rpm)
            aerodynamic_torque_kNm = aerodynamic_power_kW ./ (2π .* speed)
        else
            aerodynamic_torque_kNm = rotor_moment_Nm[1:length(solver_times)] ./ 1000
            aerodynamic_power_kW = aerodynamic_torque_kNm .* (2π .* speed)
        end
        @assert any(!iszero, aerodynamic_power_kW) "Rotor aerodynamic power was never captured"
        return aerodynamic_torque_kNm, aerodynamic_power_kW
    end

end

"""
Configure ROM, TNB, or GXBeam with the shared mesh, joints, and support constraints.
"""
module StructuralModels

    import OWENS
    const OPTIONS = ("ROM", "TNB", "GX")

    """
    Build the OWENS finite-element model and return the tower-top node.
    Fix all six degrees of freedom at the base and five at the top, leaving
    rotation about the vertical axis free at the top.
    """
    function prepare(structuralModel, mymesh, myjoint)
        structuralModel in OPTIONS || throw(ArgumentError("Use --structure=ROM, TNB or GX"))
        top_idx = Int(mymesh.structuralNodeNumbers[1, 1]) - 1
        @assert top_idx > 1 && iszero(mymesh.x[top_idx]) && iszero(mymesh.y[top_idx])
        pBC = [hcat(fill(1, 6), 1:6, zeros(Int, 6));
               hcat(fill(top_idx, 5), 1:5, zeros(Int, 5))]

        feamodel = OWENS.FEAModel(;analysisType=structuralModel, joint=myjoint,
            platformTurbineConnectionNodeNumber=1, pBC, nlOn=false, numNodes=mymesh.numNodes,
            numModes=200, RayleighAlpha=0.05, RayleighBeta=0.05, iterationType="DI")
        return feamodel, top_idx
    end

end

"""
Run one time-domain SNL34m case with the selected aerodynamic and structural models.
Build the archived turbine geometry and solve the two-way coupled response with
a prescribed rotor speed. Export rotor power,
torque, base reaction torque, and blade 1 flapwise curvature.
"""
function run_case(case_name, model_name, structuralModel, towerHeight, output_dir)
    amplitude_rpm = Dict("baseline" => 0.0, "modulated" => 1.0)[case_name]
    output_dir = abspath(output_dir)
    mkpath(output_dir)

    # Load the SNL34m geometry and material inputs and define the shared operating conditions.
    path = normpath(joinpath(dirname(realpath(pathof(OWENS))), "..", "examples", "SNL34m"))
    verbosity = 1
    turbineType = "Darrieus"
    eta = 0.5
    Nbld = 2
    rho = 1.225
    Vinf = 10.1
    RPM = 33.92871
    Nslices = 35
    ntheta = 30
    ntelem = 40
    nbelem = 60
    ncelem = 10
    nselem = 5
    ifw = false
    windINPfilename = nothing
    ifw_libfile = nothing
    Blade_Height = 41.9
    Blade_Radius = 17.1
    numTS = 401
    delta_t = 0.05
    NuMad_geom_xlscsv_file_twr = joinpath(path, "data", "NuMAD_34m_TowerGeom.csv")
    NuMad_mat_xlscsv_file_twr = joinpath(path, "data", "NuMAD_34m_TowerMaterials.csv")
    NuMad_geom_xlscsv_file_bld = joinpath(path, "data", "NuMAD_SNL34mGeomBlades.csv")
    NuMad_mat_xlscsv_file_bld = joinpath(path, "data", "NuMAD_SNL34mMaterials.csv")
    NuMad_geom_xlscsv_file_strut = joinpath(path, "data", "NuMAD_SNL34mGeomStruts.csv")
    NuMad_mat_xlscsv_file_strut = NuMad_mat_xlscsv_file_bld
    adi_lib = nothing
    aerodynamics = AerodynamicModels.prepare(model_name, path, output_dir)
    (; use_aerodyn, setup_dir, adi_rootname) = aerodynamics
    AeroModel = aerodynamics.model

    # Prescribe constant speed or one sinusoidal modulation per nominal revolution.
    profile_rpm(time) = RPM + amplitude_rpm * sinpi(2 * (RPM / 60) * time)
    # Sample the speed schedule for OWENS, which takes rotor speed in revolutions per second.
    tocp = collect(range(0.0; step=delta_t, length=numTS + 1))
    Omegaocp = profile_rpm.(tocp) ./ 60

    # Interpolate the curved blade profile and scale it to the rotor height and radius.
    controlpts = [3.6479257474344826, 6.226656883619295, 9.082267631309085, 11.449336766507562, 13.310226748873827, 14.781369210504563, 15.8101544043681, 16.566733104331984, 17.011239869982738, 17.167841319391137, 17.04306679619916, 16.631562597633675, 15.923729603782338, 14.932185789551408, 13.62712239754136, 12.075292152969496, 10.252043906945818, 8.124505683235517, 5.678738418596312, 2.8959968657512207]

    z_shape1 = collect(LinRange(0,41.9,length(controlpts)+2))
    x_shape1 = [0.0;controlpts;0.0]
    z_shape = collect(LinRange(0,41.9,60))
    x_shape = OWENS.safeakima(z_shape1,x_shape1,z_shape)
    SNL34_unit_xz = [x_shape;;z_shape]
    SNL34x = SNL34_unit_xz[:,1]./maximum(SNL34_unit_xz[:,1])
    SNL34z = SNL34_unit_xz[:,2]./maximum(SNL34_unit_xz[:,2])
    SNL34Z = SNL34z.*Blade_Height
    SNL34X = SNL34x.*Blade_Radius

    shapeZ = SNL34Z
    shapeX = SNL34X


    # Build the OWENS mesh, section properties, and aerodynamic interfaces.
    mymesh,myel,myort,myjoint,sectionPropsArray,mass_twr, mass_bld,
    stiff_twr, stiff_bld,bld_precompinput,
    bld_precompoutput,plyprops_bld,numadIn_bld,lam_U_bld,lam_L_bld,
    twr_precompinput,twr_precompoutput,plyprops_twr,numadIn_twr,lam_U_twr,lam_L_twr,aeroForces,deformAero,
    mass_breakout_blds,mass_breakout_twr,system, assembly, sections,AD15bldNdIdxRng, AD15bldElIdxRng = OWENS.setupOWENS(OWENSAero,setup_dir;
        rho,
        Nslices,
        ntheta,
        RPM,
        Vinf,
        eta,
        B = Nbld,
        H = Blade_Height,
        R = Blade_Radius,
        shapeZ,
        shapeY = zeros(length(shapeZ)),
        shapeX,
        ifw,
        delta_t,
        numTS,
        adi_lib,
        adi_rootname,
        AD15hubR = 0.0,
        windINPfilename,
        ifw_libfile,
        NuMad_geom_xlscsv_file_twr,
        NuMad_mat_xlscsv_file_twr,
        NuMad_geom_xlscsv_file_bld,
        NuMad_mat_xlscsv_file_bld,
        NuMad_geom_xlscsv_file_strut,
        NuMad_mat_xlscsv_file_strut,
        Htwr_base=towerHeight,
        ntelem,
        nbelem,
        ncelem,
        nselem,
        joint_type = 0,
        strut_twr_mountpoint = [0.03,0.97],
        strut_bld_mountpoint = [0.03,0.97],
        AeroModel,
        DynamicStallModel="BV",
        RPI=true,
        cables_connected_to_blade_base = true,
        angularOffset = pi/2,
        meshtype = turbineType)

    rotor_clearance = minimum(mymesh.z[Int.(mymesh.structuralNodeNumbers)])
    @assert isapprox(rotor_clearance, towerHeight; atol=1e-8, rtol=0) "Blade height does not match the specified clearance"
    println("Rotor ground clearance: ", rotor_clearance, " m")
    println("Structural solver: ", structuralModel)

    inputs = OWENS.Inputs(;verbosity, analysisType=structuralModel,
        tocp, Omegaocp, tocp_Vinf=[first(tocp), last(tocp)], Vinfocp=[Vinf, Vinf],
        numTS, delta_t, AD15On=use_aerodyn, aeroLoadsOn=2, usingRotorSpeedFunction=false,
        omegaControl=false, OmegaInit=first(Omegaocp),
        turbineStartup=0, generatorOn=false, driveTrainOn=false)

    feamodel, top_idx = StructuralModels.prepare(structuralModel, mymesh, myjoint)
    aero_callback, rotor_moment_Nm = AerodynamicModels.load_callback(
        aeroForces, use_aerodyn, numTS, delta_t)

    t, azimuth, speed, _, _, _, _, reactions, _, _, _, _,
        _, _, _, _, _, _, flap_curvature =
        cd(output_dir) do
            # Run in the case directory so the AC influence-matrix cache stays with its outputs.
            OWENS.Unsteady_Land(inputs; topModel=feamodel, topMesh=mymesh, topEl=myel,
                aero=aero_callback, deformAero, system, assembly)
        end

    # Sample blade 1 near the upper support, as in the normal-operation example.
    element = Int(mymesh.structuralElNumbers[1, end - 6])
    # Pair curvature stored at step i with the advanced kinematics stored at step i+1.
    curvature = vec(flap_curvature[1, element, 1:(length(t) - 1)])
    result_time = t[2:end]
    actual_rpm = 60 .* speed[2:end]
    reaction_kNm = -reactions[2:end, 6] ./ 1000

    aerodynamic_torque_kNm, aerodynamic_power_kW = AerodynamicModels.rotor_outputs(
        use_aerodyn, adi_rootname, t[1:end-1], speed[2:end], rotor_moment_Nm, delta_t, RPM)

    # Check rotor-speed tracking and assemble the time histories for export.
    reference_rpm = profile_rpm.(result_time)
    tracking_error = maximum(abs, actual_rpm - reference_rpm)
    @assert length(t) == numTS - 1
    data = hcat(result_time, azimuth[2:end], reference_rpm, actual_rpm, reaction_kNm, curvature,
                aerodynamic_torque_kNm, aerodynamic_power_kW)
    @assert tracking_error < 1e-5 "Returned rotor speed does not match the prescribed profile"
    header = "time_s,azimuth_rad,prescribed_rpm,actual_rpm,support_reaction_kNm,blade1_flapwise_curvature_per_m,aerodynamic_torque_kNm,aerodynamic_power_kW"
    @assert all(isfinite, data)
    open(joinpath(output_dir, case_name * ".csv"), "w") do io
        println(io, header)
        DelimitedFiles.writedlm(io, data, ',')
    end
    println("Completed ", model_name, " ", case_name, ": blade 1 element ", element,
            ", tower top node ", top_idx, ", time range ", extrema(result_time),
            ", maximum speed tracking error ", tracking_error, " rpm")
end

"""
Rotor ground clearance in meters, from Table I of Sandia's
34-m VAWT Testing Experiences.
https://www.nrel.gov/docs/legosti/old/6877.pdf#page=183
"""
const ROTOR_CLEARANCE_M = 7.0

"""
Return the case output path using the directory layout read by the comparison scripts.
"""
function benchmark_output(root, aero, structure)
    return joinpath(root, "results", structure, aero)
end

"""
Run one constant-target comparison case. Read the optional structure and output
directory from the command line. Use ROM when the structure is omitted.
"""
function run_prescribed_case(model, args)
    remaining = copy(args)
    structure = "ROM"
    if !isempty(remaining) && startswith(first(remaining), "--structure=")
        structure = split(popfirst!(remaining), '='; limit=2)[2]
    end
    structure in StructuralModels.OPTIONS || throw(ArgumentError("Use --structure=ROM, TNB or GX"))
    length(remaining) <= 1 || throw(ArgumentError("Expected at most one output directory"))
    output = isempty(remaining) ?
        mktempdir(; prefix="snl34m-prescribed-", cleanup=false) : only(remaining)
    println("Writing prescribed-speed case to ", output)
    run_case("baseline", model, structure, ROTOR_CLEARANCE_M, output)
end

"""
Run every aerodynamic and structural model pairing in a separate Julia process.
Record a log for each case and report failed combinations after trying all nine.
With `--dry-run`, list the combinations without starting simulations.
"""
function run_matrix(args)
    cases = [(aero=aero, structure=structure)
             for structure in StructuralModels.OPTIONS for aero in AerodynamicModels.OPTIONS]
    if args == ["--dry-run"]
        for (; aero, structure) in cases
            println(aero, " + ", structure)
        end
        return
    end
    length(args) <= 1 ||
        throw(ArgumentError("Usage: run_prescribed_rotor_speed.jl --matrix [new_output_directory | --dry-run]"))
    if isempty(args)
        root = mktempdir(; prefix="snl34m-prescribed-matrix-", cleanup=false)
    else
        root = abspath(only(args))
        mkpath(dirname(root))
        mkdir(root)
    end
    println("Writing 3 × 3 prescribed-speed study to ", root)
    project = dirname(Base.active_project())
    failed = String[]
    for (; aero, structure) in cases
        output = mkpath(benchmark_output(root, aero, structure))
        flag = "--structure=$structure"
        command = `$(Base.julia_cmd()) --project=$project $(@__FILE__) --case $aero $flag $output`
        println("Running ", aero, " + ", structure, " → ", output)
        flush(stdout)
        passed = open(joinpath(output, "run.log"), "w") do log
            success(pipeline(command; stdout=log, stderr=log))
        end
        passed || push!(failed, "$aero + $structure")
    end
    isempty(failed) || error("Failed prescribed-speed cases: $(join(failed, ", ")). See run.log in each case.")
    println("Completed all nine cases in ", root)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if !isempty(ARGS) && first(ARGS) == "--matrix"
        run_matrix(ARGS[2:end])
    elseif length(ARGS) >= 2 && first(ARGS) == "--case"
        run_prescribed_case(ARGS[2], ARGS[3:end])
    elseif length(ARGS) == 2 && first(ARGS) in ("baseline", "modulated")
        run_case(ARGS[1], "DMS", "ROM", ROTOR_CLEARANCE_M, ARGS[2])
    else
        throw(ArgumentError(
            "Usage: run_prescribed_rotor_speed.jl --matrix [new_output_directory | --dry-run] or --case DMS|AC|OLAF [--structure=ROM|TNB|GX] [output_directory]"))
    end
end
