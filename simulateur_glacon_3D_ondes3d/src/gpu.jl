# Backend CUDA pour Glacon3D : à inclure APRÈS `using CUDA` et Glacon3D.
#   using CUDA; include("src/Glacon3D.jl"); include("src/gpu.jl")
using CUDA
import .Glacon3D: Backend, launch!, todev, devsync

struct GPUBackend <: Backend end

function _gk(f, i0::Int32, j0::Int32, k0::Int32, n1::Int32, n2::Int32, N::Int32, args...)
    idx = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x
    idx > N && return nothing
    q = idx - Int32(1)
    i = i0 + q % n1
    q = q ÷ n1
    j = j0 + q % n2
    k = k0 + q ÷ n2
    f(i, j, k, args...)
    return nothing
end

function launch!(::GPUBackend, f, R::NTuple{3,UnitRange{Int}}, args...)
    ri, rj, rk = R
    n1, n2, n3 = length(ri), length(rj), length(rk)
    N = n1 * n2 * n3
    N == 0 && return nothing
    @cuda threads = 256 blocks = cld(N, 256) _gk(f, Int32(first(ri)), Int32(first(rj)), Int32(first(rk)),
        Int32(n1), Int32(n2), Int32(N), args...)
    return nothing
end
todev(::GPUBackend, A::AbstractArray) = CuArray(A)
devsync(::GPUBackend) = CUDA.synchronize()
