# Reference files from 1.4 use pairs. Julia now writes the 1.5 restart format.
function read_restart_triplets(path)
    values = reshape(parse.(Float64, split(read(path, String))), 3, :)
    @test all(iszero, values[3, :])
    return complex.(values[1, :], values[2, :])
end
