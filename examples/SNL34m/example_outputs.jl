# Set MPLBACKEND before starting Julia to select an interactive backend.
get!(ENV, "MPLBACKEND", "Agg")
import PyPlot
PyPlot.pygui(lowercase(ENV["MPLBACKEND"]) != "agg")

function snl34m_example_results(script)
    default_root = joinpath(@__DIR__, "..", "..", "SNL34m Results")
    root = get(ENV, "OWENS_SNL34M_RESULTS", default_root)
    output_dir = abspath(root, splitext(basename(script))[1])
    mkpath(joinpath(output_dir, "figs"))
    mkpath(joinpath(output_dir, "vtk"))
    return output_dir
end

function save_snl34m_figures(output_dir)
    for number in PyPlot.get_fignums()
        figure = PyPlot.figure(number)
        figure.savefig(joinpath(output_dir, "figs", "figure-$number.png"); dpi=140)
    end
end
