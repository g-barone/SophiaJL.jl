# Compares Fortran and Julia sampling outputs and writes comparison_photon.csv.
function load(path)
    data = Dict{Any,Tuple{Float64,Float64,Float64}}()
    for line in eachline(path)
        fields = split(line)
        isempty(fields) && continue

        tag = String(fields[1])
        if tag == "PHOTD"
            x = parse(Float64, fields[2])
            q2 = parse(Float64, fields[3])
            key = (tag, round(x; sigdigits = 14), round(q2; sigdigits = 14))
            data[key] = (x, q2, parse(Float64, fields[4]))
        else
            x = parse(Float64, fields[2])
            key = (tag, round(x; sigdigits = 14))
            data[key] = (x, 0.0, parse(Float64, fields[3]))
        end
    end
    return data
end

if !isempty(ARGS) && length(ARGS) != 2
    error("Uso: julia compare_photon.jl [fortran_photon.txt julia_photon.txt]")
end

fortran_path, julia_path = if isempty(ARGS)
    (joinpath(@__DIR__, "fortran_photon.txt"), joinpath(@__DIR__, "julia_photon.txt"))
else
    (ARGS[1], ARGS[2])
end

fortran_data = load(fortran_path)
julia_data = load(julia_path)
output_path = joinpath(@__DIR__, "comparison_photon.csv")

open(output_path, "w") do io
    println(io, "tag, x_or_E, q2_or_0, Fortran, Julia, drel")
    for (key, (x, q2, fortran_value)) in sort(
        collect(fortran_data);
        by = item -> (item[1][1], item[1][2]),
    )
        julia_point = get(julia_data, key, nothing)
        if julia_point === nothing
            println(
                io,
                "$(key[1]), $(x), $(q2), " *
                "$(fortran_value), NaN, MISSING",
            )
            continue
        end

        julia_value = julia_point[3]
        relative_difference = if abs(fortran_value) > 0.0
            abs(julia_value - fortran_value) / abs(fortran_value)
        else
            abs(julia_value - fortran_value)
        end
        println(
            io,
            "$(key[1]), $(x), $(q2), " *
            "$(fortran_value), $(julia_value), $(relative_difference)",
        )
    end
end

println("Comparação salva em: ", output_path)
