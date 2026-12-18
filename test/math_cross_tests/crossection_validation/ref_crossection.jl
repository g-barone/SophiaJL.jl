using SophiaJL
NX = 400; xmin = 1e-2; xmax = 1e4
open("cs_julia_all.dat", "w") do io
    for l0 in (13, 14), ndir in 0:19, j in 0:NX
        x = xmin * (xmax/xmin)^(j/NX)
        println(io, l0, " ", ndir, " ", x, " ", crossection(x, ndir, l0))
    end
end