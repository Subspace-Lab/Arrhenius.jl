# Unmodified stencil blocks are also the operator for residual certification.
# Only the diagonal Schur complements need a second copy for the factorization.
struct _CounterflowBlocks
    L::Vector{Matrix{Float64}}
    D::Vector{Matrix{Float64}}
    U::Vector{Matrix{Float64}}
    factors::Vector{Matrix{Float64}}
    pivots::Vector{Vector{LinearAlgebra.BlasInt}}
    scratch::Matrix{Float64}
end

function _resize_blocks!(a::_CounterflowBlocks, N)
    B = size(a.scratch,1)
    for (blocks,len) in ((a.L,N-1), (a.D,N), (a.U,N-1), (a.factors,N))
        old = length(blocks)
        resize!(blocks,len)
        for j in old+1:len
            blocks[j] = zeros(B,B)
        end
    end
    resize!(a.pivots,N)
    return a
end

function _CounterflowBlocks(B,N)
    a = _CounterflowBlocks(Matrix{Float64}[], Matrix{Float64}[], Matrix{Float64}[],
        Matrix{Float64}[], Vector{LinearAlgebra.BlasInt}[], zeros(B,B))
    return _resize_blocks!(a,N)
end

function Base.fill!(a::_CounterflowBlocks, value)
    for blocks in (a.L,a.D,a.U), block in blocks
        fill!(block,value)
    end
    return a
end

# The colored assembly uses LAPACK band slots. Map those directly to the three
# node blocks; entries outside the stencil are implicit zeros in row scaling.
@inline function _counterflow_block_slot(a, slot, col)
    B = size(a.scratch,1)
    row = col + slot - (4B-1)
    j, l = fldmod1(col,B)
    i, k = fldmod1(row,B)
    block = i == j ? a.D[j] : i == j+1 ? a.L[j] : i == j-1 ? a.U[i] : nothing
    return block,k,l
end

@inline function Base.setindex!(a::_CounterflowBlocks, value, slot::Int, col::Int)
    block,k,l = _counterflow_block_slot(a,slot,col)
    block[k,l] = value
end

@inline function Base.getindex(a::_CounterflowBlocks, slot::Int, col::Int)
    block,k,l = _counterflow_block_slot(a,slot,col)
    return isnothing(block) ? 0.0 : block[k,l]
end

@inline function _flame_band_add!(a::_CounterflowBlocks,B,j,k,jj,kk,value)
    block = j == jj ? a.D[j] : j == jj+1 ? a.L[jj] : a.U[j]
    @inbounds block[k,kk] += value
end

function _factor_blocks!(a, shift=0.)
    _factor_block_diagonals!(a) do S, j
        if !iszero(shift)
            for k in axes(S,1)
                S[k,k] += shift
            end
        end
    end
end

# The callback changes only the diagonal copy, retaining the raw stencil.
function _factor_block_diagonals!(update!, a)
    # Eliminate from the oxidizer end. At the fuel inlet both flux conditions
    # constrain mass flow and the local pressure-curvature column is zero.
    N = length(a.D)
    for j in N:-1:1
        S = copyto!(a.factors[j],a.D[j])
        update!(S,j)
        if j < N
            copyto!(a.scratch,a.L[j])
            LAPACK.getrs!('N',a.factors[j+1],a.pivots[j+1],a.scratch)
            mul!(S,a.U[j],a.scratch,-1.,1.)
        end
        _, piv, info = LAPACK.getrf!(S)
        iszero(info) || throw(SingularException(info))
        a.pivots[j] = piv
    end
    return a
end

function _solve_blocks!(a,trans,v)
    trans in ('N','T') || throw(ArgumentError("expected 'N' or 'T'"))
    B,N = size(a.scratch,1),length(a.D)
    x = reshape(v,B,N)
    tmp = view(a.scratch,:,1)
    @views for j in N-1:-1:1
        upper = trans == 'N' ? a.U[j] : transpose(a.L[j])
        copyto!(tmp,x[:,j+1])
        LAPACK.getrs!(trans,a.factors[j+1],a.pivots[j+1],tmp)
        mul!(x[:,j],upper,tmp,-1.,1.)
    end
    @views for j in 1:N
        if j > 1
            lower = trans == 'N' ? a.L[j-1] : transpose(a.U[j-1])
            mul!(x[:,j],lower,x[:,j-1],-1.,1.)
        end
        LAPACK.getrs!(trans,a.factors[j],a.pivots[j],x[:,j])
    end
    return v
end

# Accumulate b - A*x using an error-free product and compensated addition.
# An ordinary Float64 matvec loses the rounding error that refinement needs
# to resolve in the strongly scaled counterflow equations.
function _subtract_block_product!(hi,lo,block,x)
    @inbounds for col in eachindex(x)
        xc = x[col]
        iszero(xc) && continue
        for row in eachindex(hi)
            a = -block[row,col]
            p = a*xc
            old = hi[row]
            s = old+p
            add_error = abs(old)>=abs(p) ? (old-s)+p : (p-s)+old
            lo[row] += fma(a,xc,-p) + add_error
            hi[row] = s
        end
    end
end

function _product_blocks!(y,a,trans,x)
    trans in ('N','T') || throw(ArgumentError("expected 'N' or 'T'"))
    B,N = size(a.scratch,1),length(a.D)
    X,Y = reshape(x,B,N),reshape(y,B,N)
    @views for j in 1:N
        diag = trans == 'N' ? a.D[j] : transpose(a.D[j])
        mul!(Y[:,j],diag,X[:,j])
        if j > 1
            lower = trans == 'N' ? a.L[j-1] : transpose(a.U[j-1])
            mul!(Y[:,j],lower,X[:,j-1],1.,1.)
        end
        if j < N
            upper = trans == 'N' ? a.U[j] : transpose(a.L[j])
            mul!(Y[:,j],upper,X[:,j+1],1.,1.)
        end
    end
    return y
end

# Skip LAPACK's leading fill-in rows when operating on the raw stencil.
_flame_matrix_clear!(A::Matrix{Float64}, B) = fill!(@view(A[2B:end,:]), 0.0)
_flame_matrix_clear!(A::_CounterflowBlocks, B) = fill!(A, 0.0)
_flame_matrix_isfinite(A::Matrix{Float64}, B) = isfinite(sum(@view(A[2B:end,:])))
_flame_matrix_isfinite(A::_CounterflowBlocks, B) =
    all(block -> isfinite(sum(block)), A.L) && all(block -> isfinite(sum(block)), A.D) &&
    all(block -> isfinite(sum(block)), A.U)

function _flame_matrix_zero_row!(A::Matrix{Float64}, B, N, j, k)
    row = (j-1)*B+k
    @inbounds for col in max(1,(j-2)*B+1):min(N,j+1)*B
        A[4B-1+row-col,col] = 0.0
    end
end

function _flame_matrix_zero_row!(A::_CounterflowBlocks, B, N, j, k)
    @views begin
        j > 1 && fill!(A.L[j-1][k,:], 0.0)
        fill!(A.D[j][k,:], 0.0)
        j < N && fill!(A.U[j][k,:], 0.0)
    end
    return nothing
end
