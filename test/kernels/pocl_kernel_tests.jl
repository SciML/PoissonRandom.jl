using PoissonRandom, KernelAbstractions, Test

# `pois_rand` must compile inside a KernelAbstractions kernel on the POCL CPU
# backend (OpenCL via SPIR-V), which rejects recursive functions. With bounds
# checks forced on, `prod(2:K)` in `procf` used to leave a recursive
# `Base.mapreduce_impl` in the kernel, which then failed to link. CI forces
# bounds checks; a plain local `Pkg.test()` does not, so this file reruns itself
# with `--check-bounds=yes` in that case.
if Base.JLOptions().check_bounds == 1
    @kernel function pois_rand_kernel!(out, @Const(λs))
        i = @index(Global, Linear)
        @inbounds out[i] = pois_rand(PassthroughRNG(), λs[i])
    end

    @testset "pois_rand in a POCL kernel" begin
        backend = CPU()
        n = 4096
        # One kernel is compiled per rate type. At run time, λ = 3 uses
        # count_rand, and 7 and 50 use ad_rand, whose procf takes the K < 10
        # (factorial) and K >= 10 branches respectively.
        for T in (Float64, Float32), λ in T.((3, 7, 50))
            λs = KernelAbstractions.allocate(backend, T, n)
            fill!(λs, λ)
            out = KernelAbstractions.allocate(backend, Int, n)
            pois_rand_kernel!(backend)(out, λs; ndrange = n)
            KernelAbstractions.synchronize(backend)
            samples = Array(out)
            @test all(>=(0), samples)
            # Poisson(λ) has mean λ; the standard error here is sqrt(λ / n) < 0.12.
            @test abs(sum(samples) / n - λ) < 0.5
        end
    end
else
    @testset "pois_rand in a POCL kernel (--check-bounds=yes)" begin
        cmd = `$(Base.julia_cmd()) --check-bounds=yes --startup-file=no
               --project=$(Base.active_project()) $(@__FILE__)`
        @test success(pipeline(cmd; stdout, stderr))
    end
end
