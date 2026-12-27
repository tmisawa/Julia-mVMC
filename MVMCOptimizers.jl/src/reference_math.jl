# A one-ulp change to a projection ratio or to the scale of the Slater
# coefficients can alter a later SR-CG solve. Share the reference libm
# operations with the scaled Lanczos calculations on glibc platforms.
@static if Sys.islinux() && Base.BinaryPlatforms.libc(Base.BinaryPlatforms.HostPlatform()) == "glibc"
    const USE_GLIBC_MATH = true
    reference_cube(x) = ccall((:pow, "libm.so.6"), Cdouble, (Cdouble, Cdouble), x, 3.0)
    reference_log(x) = ccall((:log, "libm.so.6"), Cdouble, (Cdouble,), x)
    reference_clog(z::ComplexF64) = ccall((:clog, "libm.so.6"), ComplexF64, (ComplexF64,), z)
    reference_log1p(x) = ccall((:log1p, "libm.so.6"), Cdouble, (Cdouble,), x)
    reference_exp(x) = ccall((:exp, "libm.so.6"), Cdouble, (Cdouble,), x)
    reference_hypot(x, y) = ccall((:hypot, "libm.so.6"), Cdouble, (Cdouble, Cdouble), x, y)
else
    const USE_GLIBC_MATH = false
    reference_cube(x) = x^3
    reference_log(x) = log(x)
    reference_clog(z::ComplexF64) = log(z)
    reference_log1p(x) = log1p(x)
    reference_exp(x) = exp(x)
    reference_hypot(x, y) = hypot(x, y)
end
reference_abs(z) = reference_hypot(real(z), imag(z))
