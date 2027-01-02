# Pkg also passes -L to precompilation processes.
if !Base.generating_output()
    import QuantumSavory
    source = pkgdir(QuantumSavory.QuantumSymbolics)
    @info "QuantumSavory loaded QuantumSymbolics" source
    @assert samefile(source, dirname(@__DIR__))
end
