"""Restarted GMRES with optional right Jacobi or ILU(0) preconditioning."""
function gmres(a::CSRMatrix, b; restart=30, rtol=1e-10, atol=0.0, max_iterations=1000,
               jacobi=false, capture=false, preconditioner=nothing)
    validate_csr(a.rows, a.cols, a.offsets, a.indices, a.values)
    n = a.rows
    b = Float64.(b)
    a.cols == n && length(b) == n && all(isfinite, b) ||
        throw(ArgumentError("GMRES requires square matrix and finite matching vector"))
    restart isa Integer && 1 <= restart <= 1024 &&
        max_iterations isa Integer && 0 <= max_iterations <= 100000 &&
        isfinite(rtol) && 0 <= rtol < 1 && isfinite(atol) && atol >= 0 &&
        jacobi isa Bool && capture isa Bool || throw(ArgumentError("invalid GMRES options"))
    preconditioner === nothing ||
        (preconditioner isa ILU0 && !jacobi && preconditioner.factors.rows == n) ||
        throw(ArgumentError("incompatible preconditioner"))

    diagonal = ones(n)
    if jacobi
        for row in 1:n
            entry = csr_find(a, row, row - 1)
            entry <= a.offsets[row+1] && a.indices[entry] == row - 1 && a.values[entry] != 0 ||
                throw(ArgumentError("Jacobi requires nonzero diagonal"))
            diagonal[row] = a.values[entry]
        end
    end
    apply_right(v) = preconditioner === nothing ? v ./ diagonal : ilu_apply(preconditioner, v)
    product_failure(e) = e isa ArgumentError || e isa OverflowError ||
        (e isa ErrorException && e.msg == "sparse multiplication outside float64 range")
    norm(v) = foldl(hypot, v; init=0.0)

    # The initial guess is zero. Only accepted updates extend the histories.
    x = zeros(n)
    residual = copy(b)
    history = [norm(residual)]
    estimates = copy(history)
    frames = capture ? [copy(x)] : Vector{Float64}[]
    restarts = Int[]
    result(reason, solution) = (
        x=copy(solution), converged=reason == "converged", iterations=length(history)-1,
        reason=reason, residuals=copy(history), estimated_residuals=copy(estimates),
        iterates=copy(frames), restarts=copy(restarts),
    )

    threshold = max(atol, rtol * history[1])
    cycle_size = min(restart, n, max_iterations)
    isfinite(history[1]) || return result("nonfinite", x)
    history[1] <= threshold && return result("converged", x)

    while length(history) - 1 < max_iterations
        # Each cycle starts at the last accepted solution and its true residual.
        accepted = length(history) - 1
        accepted > 0 && push!(restarts, accepted)
        cycle_start = x
        beta = norm(residual)
        basis = [residual ./ beta]
        hessenberg = zeros(cycle_size + 1, cycle_size)
        cosines = zeros(cycle_size)
        sines = zeros(cycle_size)
        rhs = zeros(cycle_size + 1)
        rhs[1] = beta
        coefficients = similar(cosines)

        for column in 1:min(cycle_size, max_iterations - accepted)
            # Arnoldi expansion for A * M⁻¹, with two modified Gram-Schmidt passes.
            work = try
                matvec(a, apply_right(basis[column]))
            catch e
                product_failure(e) || rethrow()
                return result("nonfinite", x)
            end
            original_norm = norm(work)
            gmres_reorthogonalize!(work, hessenberg, basis, column)
            remainder_norm = norm(work)
            isfinite(original_norm) && isfinite(remainder_norm) &&
                all(isfinite, view(hessenberg, 1:column, column)) || return result("nonfinite", x)

            # A negligible remainder leaves no reliable new direction. The true
            # residual will decide whether this is a happy breakdown.
            breakdown = remainder_norm <= 8 * eps(Float64) * original_norm
            hessenberg[column+1, column] = breakdown ? 0.0 : remainder_norm
            if !breakdown
                work ./= remainder_norm
                push!(basis, work)
            end

            # Update the QR factorization of the reduced least-squares problem.
            gmres_apply_rotations!(hessenberg, cosines, sines, column)
            pivot = hypot(hessenberg[column, column], hessenberg[column+1, column])
            isfinite(pivot) || return result("nonfinite", x)
            pivot != 0 || return result("breakdown", x)
            cosines[column] = hessenberg[column, column] / pivot
            sines[column] = hessenberg[column+1, column] / pivot
            hessenberg[column, column] = pivot
            hessenberg[column+1, column] = 0.0
            rhs[column+1] = -sines[column] * rhs[column]
            rhs[column] = cosines[column] * rhs[column]

            # Solve R y = rhs, then form x_start + M⁻¹ V y.
            gmres_back_substitute!(coefficients, hessenberg, rhs, column) ||
                return result("breakdown", x)
            correction = try
                apply_right([sum(basis[k][i] * coefficients[k] for k in 1:column) for i in 1:n])
            catch e
                e isa ArgumentError || e isa OverflowError || rethrow()
                return result("nonfinite", x)
            end
            candidate = cycle_start .+ correction
            all(isfinite, view(coefficients, 1:column)) && all(isfinite, candidate) &&
                isfinite(rhs[column+1]) || return result("nonfinite", x)

            # Recompute b - A*x before accepting. The projected estimate is diagnostic.
            product = try
                matvec(a, candidate)
            catch e
                product_failure(e) || rethrow()
                return result("nonfinite", x)
            end
            candidate_residual = b .- product
            residual_norm = norm(candidate_residual)
            isfinite(residual_norm) || return result("nonfinite", x)

            x, residual = candidate, candidate_residual
            push!(history, residual_norm)
            push!(estimates, abs(rhs[column+1]))
            capture && push!(frames, copy(x))
            residual_norm <= threshold && return result("converged", x)
            breakdown && return result("breakdown", x)
        end
        x == cycle_start && return result("stagnation", x)
    end
    result("iteration_limit", x)
end

function gmres_reorthogonalize!(work, hessenberg, basis, column)
    # Both passes contribute to the same column of H.
    for _ in 1:2, k in 1:column
        projection = sum(basis[k][i] * work[i] for i in 1:length(work))
        hessenberg[k, column] += projection
        for i in 1:length(work)
            work[i] -= projection * basis[k][i]
        end
    end
end

function gmres_apply_rotations!(hessenberg, cosines, sines, column)
    for k in 1:column-1
        top = hessenberg[k, column]
        bottom = hessenberg[k+1, column]
        hessenberg[k, column] = cosines[k] * top + sines[k] * bottom
        hessenberg[k+1, column] = -sines[k] * top + cosines[k] * bottom
    end
end

function gmres_back_substitute!(coefficients, upper, rhs, column)
    for row in column:-1:1
        upper[row, row] != 0 || return false
        total = 0.0
        for k in row+1:column
            total += upper[row, k] * coefficients[k]
        end
        coefficients[row] = (rhs[row] - total) / upper[row, row]
    end
    true
end
