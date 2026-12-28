function compare_table(reference, actual, expected_rows; exact=false)
    rows = 0
    differences = 0
    max_error = 0.0
    open(reference) do c
        open(actual) do jl
            while !eof(c) && !eof(jl)
                left, right = readline(c), readline(jl)
                if startswith(left, "#")
                    startswith(right, "#") || error("Missing header in $actual")
                    continue
                end
                rows += 1
                a, b = split(left), split(right)
                length(a) == length(b) > 0 || error("Column count differs in $actual row $rows")
                for col in eachindex(a)
                    x, y = parse(Float64, a[col]), parse(Float64, b[col])
                    isfinite(x) && isfinite(y) || error("Nonfinite value in $actual row $rows column $col")
                    differences += x != y
                    max_error = max(max_error, abs(x - y))
                    (exact ? x == y : isapprox(x, y; atol=1e-8, rtol=1e-8)) ||
                        error("$actual row $rows column $col has C=$x Julia=$y")
                end
            end
            eof(c) && eof(jl) || error("File lengths differ for $actual")
        end
    end
    rows == expected_rows || error("Expected $expected_rows rows in $actual, found $rows")
    println("  $(basename(reference))  rows=$rows  unequal=$differences  max_abs=$max_error")
end
