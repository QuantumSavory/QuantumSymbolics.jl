using Test
using QuantumSymbolics
using SymbolicUtils: term
using QuantumSymbolics: symbollabel, isexpr  # if isexpr errors, use: using SymbolicUtils: isexpr

@testset "Fock" begin
    state1 = FockState(1)
    state2 = FockState(2)
    cstate = CoherentState(im)
    phase1 = PhaseShiftOp(0)
    phase2 = PhaseShiftOp(pi)
    displace = DisplaceOp(im)
    squeezeop = SqueezeOp(pi)
    twosqueezeop = TwoSqueezeOp(pi)
    sstate = SqueezedState(pi)
    tsstate = TwoSqueezedState(pi)

    @testset "ladder and number operators" begin
        @test isequal(qsimplify(Destroy*vac, rewriter=qsimplify_fock), SZeroKet())
        @test isequal(qsimplify(Create*state1, rewriter=qsimplify_fock), term(sqrt, 2)*state2)
        @test isequal(qsimplify(Destroy*state2, rewriter=qsimplify_fock), term(sqrt, 2)*state1)
        @test isequal(qsimplify(N*state2, rewriter=qsimplify_fock), 2*state2)
        @test isequal(qsimplify(Destroy*cstate, rewriter=qsimplify_fock), im*cstate)
    end

    @testset "Displacement and phase operators" begin
        @test isequal(qsimplify(phase1*cstate, rewriter=qsimplify_fock), CoherentState(im))
        @test isequal(qsimplify(dagger(phase2)*Destroy*phase2, rewriter=qsimplify_fock), Destroy*exp(-im*pi))
        @test isequal(qsimplify(phase2*Destroy*dagger(phase2), rewriter=qsimplify_fock), Destroy*exp(im*pi))
        @test isequal(qsimplify(dagger(displace)*Destroy*displace, rewriter=qsimplify_fock), Destroy + im*IdentityOp(inf_fock_basis))
        @test isequal(qsimplify(dagger(displace)*Create*displace, rewriter=qsimplify_fock), Create - im*IdentityOp(inf_fock_basis))
        @test isequal(qsimplify(displace*vac, rewriter=qsimplify_fock), cstate)
    end

    @testset "Squeeze operators" begin
        @test isequal(qsimplify(squeezeop*vac, rewriter=qsimplify_fock), sstate)
        @test isequal(qsimplify(twosqueezeop*(vac ⊗ vac), rewriter=qsimplify_fock), tsstate)
    end

    @testset "symbollabel" begin
        @test symbollabel(NumberOp()) == "n"
        @test symbollabel(CreateOp()) == "a†"
        @test symbollabel(DestroyOp()) == "a"

        # the constants are the same objects as the constructed types
        @test symbollabel(N) == "n"
        @test symbollabel(Create) == "a†"
        @test symbollabel(Destroy) == "a"

        # parametrized labels interpolate the field
        @test symbollabel(TwoSqueezedState(pi)) == "0,π"
        @test symbollabel(TwoSqueezedState(2)) == "0,2"
        @test symbollabel(TwoSqueezeOp(pi)) == "S₂(π)"
        @test symbollabel(TwoSqueezeOp(0.5)) == "S₂(0.5)"
        @test symbollabel(BosonicThermalState(2)) == "ρₜₕ(2)"
        @test symbollabel(BosonicThermalState(0.25)) == "ρₜₕ(0.25)"
        @test symbollabel(BeamSplitterOp(0.5)) == "B(0.5)"
        @test symbollabel(BeamSplitterOp(1//2)) == "B(1//2)"

        # the label changes when the parameter changes
        @test symbollabel(BeamSplitterOp(0.3)) != symbollabel(BeamSplitterOp(0.7))
        @test symbollabel(tsstate) == symbollabel(TwoSqueezedState(pi))
    end

    @testset "isexpr" begin
        # single-boson gates
        @test !isexpr(PhaseShiftOp(0))
        @test !isexpr(DisplaceOp(im))
        @test !isexpr(SqueezeOp(pi))

        # two-boson gates
        @test !isexpr(TwoSqueezeOp(pi))
        @test !isexpr(BeamSplitterOp(0.5))

        # dispatch on the abstract gate types
        for g in (phase1, phase2, displace, squeezeop, twosqueezeop, BeamSplitterOp(0.5))
            @test !isexpr(g)
        end
    end
end