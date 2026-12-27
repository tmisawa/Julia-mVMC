# Canonical sampling with configuration-dependent pairing. The occupation
# basis and Fock signs are shared with the variable-number measurement code.
function validate_backflow(data)
    p=data.modpara
    !p.grand_canonical &&
    !p.stabilized_lanczos &&
    p.nsp_gauss_leg==1 &&
    p.nlocspin==0 &&
    p.nex_update_path in (0, 1) &&
    p.lanczos_mode in (0, 1) &&
    p.lanczos_step == 1 &&
    p.lanczos_guide_eps==0 &&
    (
        data.i_flg_orbital_general==0 ? p.two_sz==0 :
        p.nex_update_path==0 && (
            p.two_sz == -1 ||
            (iseven(p.two_sz) && abs(p.two_sz) <= 2min(p.nelec, p.nsite-p.nelec))
        )
    ) &&
    !has_rbm_terms(data) &&
    (isempty(data.opt_trans) || (data.i_flg_orbital_general != 0 && length(data.opt_trans) == 1)) &&
    data.update_weights===nothing ||
        throw(ArgumentError("Unsupported BackFlow combination. Use run_mvmc_150"))
    if !isempty(data.nbody_g) || !isempty(data.nbody_inter_all)
        get_all_complex_flag(data) && p.lanczos_mode == 0 ||
            throw(ArgumentError("BackFlow N-body terms require complex parameters and NLanczosMode=0"))
        validate_nbody(data)
    end
    if p.lanczos_mode==1
        p.vmc_calc_mode==1 && isempty(data.nbody_inter_all) &&
            isempty(data.pair_hop_terms) && isempty(data.exchange_terms) &&
            isempty(data.inter_all_terms) ||
            throw(ArgumentError("BackFlow Lanczos requires PhysCal with diagonal and Transfer terms only"))
    end
    if data.i_flg_orbital_general != 0 && p.reweight == 1
        throw(ArgumentError("FSZ BackFlow requires reweight=0"))
    end
    if data.i_flg_orbital_general != 0 && p.two_sz != -1
        all(t->t.spin1==t.spin2, data.transfer_terms) &&
        all(t->t.spin1==t.spin2, data.green_one_terms) &&
        all(t->t.spin_i1==t.spin_j1 && t.spin_i2==t.spin_j2, data.green_two_ex_terms) &&
        all(t->t.spin1==t.spin2 && t.spin3==t.spin4, data.green_two_terms) &&
        all(
            t->all(x->x[2]==x[4], t.factors),
            Iterators.flatten((data.nbody_g, data.nbody_inter_all)),
        ) || throw(ArgumentError("Fixed-Sz BackFlow requires spin-conserving operators"))
    end
    0<p.nelec<=p.nsite || throw(ArgumentError("Invalid BackFlow particle number"))
    return nothing
end

struct BackflowBasis
    index::Matrix{Int}
    sign::Matrix{Int}
    orbitals::Vector{ComplexF64}
    trans::Vector{Vector{Int}}
    phases::Vector{Vector{Int}}
    channels::Matrix{Int}
    active::BitVector
    neighbors::Vector{Vector{NTuple{3,Int}}}
    params::Vector{ComplexF64}
end

function BackflowBasis(data)
    if data.i_flg_orbital_general == 0
        idx, sgn, v=build_orbital_idx_sgn_matrices(data)
    else
        idx, sgn=data.orbital_idx_matrix, data.orbital_sgn
        v=zeros(ComplexF64, MVMCExpertModeParsers.count_orbital_parameters(data))
        for term in data.orbital_terms
            v[term.idx+1]=term.value
        end
    end
    trans, phase = canonical_translations(data)
    m=(isqrt(1+8length(data.bf_params))-1)÷2
    channels=zeros(Int, m, m)
    k=0
    for i = 1:m, j = i:m
        k+=1
        channels[i, j]=channels[j, i]=k
    end
    return BackflowBasis(
        idx,
        sgn,
        v,
        trans,
        phase,
        channels,
        falses(data.modpara.nsite),
        data.bf_neighbors,
        data.bf_params,
    )
end

function bf_activate!(basis, num, L)
    for i = 1:L
        basis.active[i] =
            num[i]==num[i+L]==1 &&
            any(b -> num[b[1]+1]==num[b[1]+1+L]==0, basis.neighbors[i])
    end
end

# Each occupied endpoint activates at most one of the three nonlocal
# channels per neighbor. Index 1 is the on-site channel.
@inline function bf_channel(num, i, k, shell, spin, L)
    i==k && return 1
    double = num[i+(1-spin)*L]!=0
    num[k+spin*L]!=0 && return 0
    opposite = num[k+(1-spin)*L]!=0
    return 3*(shell-1) + (double==opposite ? 4 : double ? 2 : 3)
end

function bf_pair(basis, num, L, u, v, q, gradient = nothing, weight = zero(ComplexF64))
    s, i0=divrem(u, L)
    t, j0=divrem(v, L)
    i, j=i0+1, j0+1
    general = size(basis.index, 1)==2L
    trans=basis.trans[q]
    phase=basis.phases[q]
    result=zero(ComplexF64)
    for (k0, sk, pk) in basis.neighbors[i]
        k=k0+1
        a=bf_channel(num, i, k, sk, s, L)
        a==0 && continue
        for (l0, sl, pl) in basis.neighbors[j]
            l=l0+1
            b=bf_channel(num, j, l, sl, t, L)
            b==0 && continue
            p=basis.channels[a, b]
            x, y=trans[k]+1, trans[l]+1
            if general
                x+=s*L
                y+=t*L
            end
            r=basis.index[x, y]+1
            r==0 && continue
            # Covariance of signed bonds reduces the product of transformed
            # phases and center signs to the original phases and neighbor signs.
            sign=pk*pl*phase[k]*phase[l]*basis.sign[x, y]
            use_base=basis.active[i] || basis.active[j]
            eta=p==1 ? (use_base ? real(basis.params[1]) : 1.0) : -basis.params[p]
            result+=sign*eta*basis.orbitals[r]
            if gradient !== nothing
                gradient[length(basis.params)+r]+=weight*sign*eta
                if p!=1 || use_base
                    gradient[p]+=weight*sign*(p==1 ? 1 : -1)*basis.orbitals[r]
                end
            end
        end
    end
    return result
end

function bf_slater!(cache, cfg, n, L)
    basis=cache.backflow
    bf_activate!(basis, cfg.ele_num, L)
    for q in eachindex(cache.data.qp_weights.qp_full_weight)
        offset=(q-1)*(2L)^2
        for b = 2:n, a = 1:(b-1)
            i, j=cfg.ele_idx[a], cfg.ele_idx[b]
            if cache.anti
                (i>=L || j<L) && continue
                value=bf_pair(basis, cfg.ele_num, L, i, j, q)
            else
                value=bf_pair(basis, cfg.ele_num, L, i, j, q)-bf_pair(
                    basis,
                    cfg.ele_num,
                    L,
                    j,
                    i,
                    q,
                )
            end
            cache.slater[offset+i*2L+j+1]=value
            cache.slater[offset+j*2L+i+1]=-value
        end
    end
end

function bf_gradient!(o, cache, mask, psi, gradient, work, vt; legacy_sr = false)
    d = cache.data
    L = d.modpara.nsite
    m = d.modpara.nelec
    n = 2m
    cfg = gc_config!(cache, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, d)
    np = length(cfg.ele_proj_cnt)
    fill!(o, 0)
    set_projection_diff!(o, cfg.ele_proj_cnt, np)
    fill!(gradient, 0)
    bf_slater!(cache, cfg, n, L)
    for (q, w) in enumerate(d.qp_weights.qp_full_weight)
        pf = gc_inverse_component!(cache, cfg.ele_idx, n, q, L, work, vt)
        for j = 2:n, i = 1:(j-1)
            cache.anti && !(i<=m<j) && continue
            cofactor =
                pf === nothing ? gc_cofactor!(cache, cfg.ele_idx, n, i, j, q, L) :
                pf*cache.matrix[j, i]
            u, v=cfg.ele_idx[i], cfg.ele_idx[j]
            bf_pair(cache.backflow, cfg.ele_num, L, u, v, q, gradient, w*cofactor/psi)
            cache.anti ||
                bf_pair(cache.backflow, cfg.ele_num, L, v, u, q, gradient, -w*cofactor/psi)
        end
    end
    for (k, val) in enumerate(gradient)
        o[2*(np+k)+1]=val
        # Im(ProjBF[0]) is always fixed. The legacy BackFlowDiff_fcmp
        # still stores i times its real derivative here. The SR cutoff
        # uses the entire diagonal before applying optimization flags.
        if k != 1 || legacy_sr
            o[2*(np+k)+2]=im*val
        end
    end
end

# The native sampler rebuilds the Slater matrix on each cache miss.
# Select the upstream SR convention independently of that implementation.
function init_backflow_path(data, ctx)
    isempty(data.bf_params) && return false
    force = sampler_switch("MVMC_BF_FORCE_CANONICAL_NONFSZ", ctx) == 1
    if is_output_rank(ctx) && data.i_flg_orbital_general == 0
        reason = force ? "forced_canonical" : "full_rebuild"
        ap = Int(data.modpara.nmp_trans < 0)
        println("BackFlow non-FSZ path: canonical (reason=$reason, force_canonical=$(Int(force)), APFlag=$ap)")
    end
    return !force && data.i_flg_orbital_general == 0 &&
           abs(data.modpara.nmp_trans) == 1 &&
           first(data.qp_trans) == 0:(data.modpara.nsite - 1) &&
           all(==(1), first(data.qp_trans_sgn))
end
