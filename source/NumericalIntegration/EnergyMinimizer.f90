!>-----------------------------------------------------------------------------------------------
!> @author Rasmus Bjoerk, rabj@dtu.dk, DTU, 2026
!> @brief
!> Energy minimizer for a set of unit vectors: steepest descent on the unit sphere with
!> Barzilai-Borwein step lengths, following Exl et al., J. Appl. Phys. 115, 17D118 (2014).
!>
!> The module knows nothing about micromagnetics. The caller provides a routine that returns the
!> effective field H for a given state m, and one that returns the energy terms of the state the
!> field was last evaluated at. The state has the layout used everywhere in MagTense:
!> mx = m(1:n), my = m(n+1:2n), mz = m(2n+1:3n), and H is laid out the same way.
!>
!> The descent direction of vector i is m_i x (m_i x H_i), the same vector that drives the damping
!> term of the Landau-Lifshitz equation, and the update
!>     m1 = ( (1 - tau^2 |t|^2/4) m0 - tau m0 x t ) / (1 + tau^2 |t|^2/4),   t = m0 x H,
!> is the exact solution of the midpoint rule m1 = m0 - (tau/2) (m0 + m1) x t, so that |m| = 1 is
!> preserved to rounding. One field evaluation per iteration.
!>
!> Convergence is declared when max_i |m_i x H_i| / H_scale < tol. Two safeguards keep the
!> non-monotone Barzilai-Borwein iteration in check: no vector rotates by more than maxrot in one
!> iteration, and an energy watchdog halves the step when the energy would rise above the largest
!> of the last n_hist iterates (Grippo-Lampariello-Lucidi style). A descent that reaches the
!> iteration cap while its energy is still falling is given another maxiter iterations, up to
!> n_extend_max times: next to a switching field the soft mode makes the descent slow but steady, and
!> on a fine grid the ODE integration costs far more than finishing it. If the iteration cap is hit
!> without that progress, or the watchdog stalls, the caller's ODE integration is run once from the
!> current state (when fallback is set) and the minimizer is restarted from its result - this is what
!> carries a hysteresis loop through a switching event, where the state sits near a saddle.
!>
!> A caller that will reject a state whose mean has moved too far (the adaptive hysteresis loop) can
!> set abort_dM: the weighted mean of m is then compared with abort_ref every abort_every iterations,
!> and before and after the ODE fallback, and the relaxation is abandoned (status 3) as soon as it
!> has moved further than abort_dM, instead of being run to convergence or through the fallback only
!> to be rejected afterwards.
!>
!> With a diagonal preconditioner (precond, one factor per vector, e.g. a typical curvature over the
!> vector's own), vector i steps tau * precond(i) and the Barzilai-Borwein lengths are taken in that
!> metric, so that a few very stiff vectors (small cells with a large exchange coupling) no longer set
!> the step of all others. The convergence test is unchanged.
!>
!> With stall_window set, a descent whose best torque is within stall_mult * tol but has not fallen by
!> stall_gain over stall_window iterations is stuck there, and its best state is accepted (status 4, so
!> the caller can shorten its next field step) instead of running on to the iteration cap and the
!> fallback. Near a switching field, or on meshes with very stiff small cells, the torque can stagnate
!> just above tol for tens of thousands of iterations. Above the band nothing changes.
!>
!> A vanishing torque is also what a saddle point looks like, and a symmetric starting state sits on
!> one. When saddle_check is set, a converged state is therefore nudged by a small random rotation of
!> every vector and relaxed again; a minimum takes the nudge back and is returned unperturbed, a
!> saddle lets the state fall to a lower energy, which is then checked the same way.
!>-----------------------------------------------------------------------------------------------
module EnergyMinimizer

    use ODE_Solvers
    use integrationDataTypes
    implicit none

    !> Interface of the field routine: H is the effective field at the state m, both of size 3n
    abstract interface
        subroutine heff_fct( m, H )
            real,dimension(:),intent(in) :: m
            real,dimension(:),intent(out) :: H
        end subroutine heff_fct
    end interface

    !> Interface of the energy routine: the energy terms [J] of the state the field was last
    !> evaluated at. Only the sum is used here; the terms are carried so the caller can reuse it.
    abstract interface
        subroutine energy_fct( E )
            real,dimension(5),intent(out) :: E
        end subroutine energy_fct
    end interface

    !> Settings of the minimizer
    type MinimizerSettings
        real :: tol = 1.0e-5          !> Convergence criterion on max_i |m_i x H_i| / H_scale
        integer :: maxiter = 10000    !> Iteration cap per call (per round when the fallback is used)
        real :: maxrot = 0.3          !> Largest rotation of any vector in one iteration [rad]
        integer :: fallback = 1       !> 1: fall back to the ODE integration when stalled, 0: give up
        integer :: saddle_check = 1   !> 0: accept a converged state as it is, 1: nudge it and relax again, 2: lowest Hessian eigenvalue by Lanczos, descending along the eigenvector when it is negative
        real :: saddle_pert = 1.0e-2  !> Size of that nudge, the rotation of each vector [rad]
        real :: H_scale = 1.0         !> Field scale that makes the torque criterion dimensionless, e.g. max(Ms)
        real :: E_scale = 1.0         !> Energy scale for the watchdog tolerance, e.g. 1/2 mu0 Ms^2 V
        integer :: display_every = 100 !> Progress message every this many iterations
        real :: tau_init = 0.0        !> Step length of the first iteration [rad per field unit]; 0 rotates the most-torqued vector by rot_init instead
        real :: eig_tol = 1.0e-2      !> saddle_check 2: relative accuracy of the lowest Hessian eigenvalue (absolute floor eig_tol * H_scale / 100)
        integer :: eig_maxiter = 60   !> saddle_check 2: cap on the Lanczos steps per check (one field evaluation each)
        real,dimension(:),allocatable :: weights !> saddle_check 2: weight of every vector in the energy, Ms_i V_i; uniform when not allocated
        real,dimension(:),allocatable :: eig_start !> saddle_check 2: Lanczos start vector (3n), e.g. the eigenvector of a similar state; random when not allocated. Copied; hand it over in result%eig_vec instead to avoid the copy
        real,dimension(:),allocatable :: precond !> Diagonal preconditioner: vector i steps tau * precond(i) (n), e.g. a typical over its own curvature; plain BB when not allocated
        integer :: stall_window = 0   !> Stall exit: iterations without a stall_gain improvement of the best torque after which a descent is stuck (0: off)
        real :: stall_mult = 2.0      !> Stall exit: a stuck descent whose best torque is within stall_mult * tol is accepted (status 4)
        real :: abort_dM = 0.0        !> Short-circuit: abandon the relaxation once |<m> - abort_ref| exceeds this (0: off)
        real,dimension(3) :: abort_ref = 0.0 !> Short-circuit: the reference mean, e.g. that of the last accepted state
        real,dimension(:),allocatable :: abort_w !> Short-circuit: weight of every vector in the mean (n, summing to 1); uniform when not allocated
    end type MinimizerSettings

    !> What the minimizer reports back
    type MinimizerResult
        integer :: n_iter = 0         !> Iterations over all rounds
        real :: torque = 0.0          !> Final max_i |m_i x H_i| / H_scale
        integer :: status = 2         !> 0 converged, 1 converged after an ODE fallback, 2 not converged, 3 abandoned by the short-circuit (abort_dM), 4 accepted while stuck within stall_mult * tol
        real :: tau_last = 0.0        !> Step length of the last iteration, a curvature estimate the next call can start from (tau_init)
        real :: eig_min = 0.0         !> saddle_check 2: lowest Hessian eigenvalue of the returned state, relative to H_scale
        integer :: n_eig = 0          !> saddle_check 2: Lanczos steps spent over all checks
        real,dimension(:),allocatable :: eig_vec !> saddle_check 2: the eigenvector of eig_min (3n), tangent to the returned state. Allocated on entry it is the Lanczos start vector, like eig_start
    end type MinimizerResult

    integer,parameter,private :: n_hist = 10         !> Window of the non-monotone energy watchdog
    integer,parameter,private :: n_shrink_max = 30   !> Consecutive step halvings before the iteration is declared stalled
    integer,parameter,private :: n_round_max = 3     !> Minimizer rounds: the first plus up to two restarts after a fallback
    integer,parameter,private :: n_extend_max = 4    !> Extensions of a descent by maxiter iterations while its energy is still falling
    real,parameter,private :: extend_lows = 0.01     !> Still falling: this fraction of the last quarter of maxiter iterations, and at least 3, set a new lowest energy
    integer,parameter,private :: n_saddle_max = 3    !> Saddle checks per round before the state is accepted as it is
    integer,parameter,private :: n_saddle_iter = 100 !> Iterations a perturbed state gets to fall below the unperturbed energy
    real,parameter,private :: rot_init = 1.0e-3      !> Rotation of the most-torqued vector in the first step [rad]
    real,parameter,private :: E_rise_rel = 1.0e-6    !> Allowed energy rise per step, relative to E_scale
    real,parameter,private :: eig_step = 1.0e-4      !> Rotation of the most displaced vector in the finite-difference Hessian product [rad]
    logical,parameter,private :: eig_debug = .false. !> Report every Lanczos step (development aid)
    !> Precision the Lanczos vectors are stored in. They are held in the tangent coordinates of each
    !> vector (two numbers per cell instead of three, see tangentPack), and single precision is
    !> enough: the Hessian products they span are finite differences of a field that is itself
    !> evaluated in single precision (the demag field), with a relative error near 1e-3, and the
    !> eigenvalue is only wanted to eig_tol = 1e-2. A vector then takes 2 x 4 = 8 bytes per cell
    !> instead of 3 x 8 = 24. All arithmetic on the vectors is still done in double precision.
    integer,parameter,private :: lanczos_kind = selected_real_kind(6, 37)
    !> Most Lanczos vectors held at once, and the Ritz vectors a full basis is restarted with (see
    !> lowestEigenpair). The basis takes 8 x eig_basis bytes per cell.
    integer,parameter,private :: eig_basis = 24
    integer,parameter,private :: eig_keep = 8
    private :: tangentBasis, tangentPack, tangentUnpack, tangentUnpackStored
    private :: lanczosSweep, lanczosStore, lanczosCombine, lanczosRestart
    !> Entries per task of the loops over the state. The minimizer runs on the master thread of the
    !> solver's parallel region, so these loops are split into blocks, each an OpenMP task for the
    !> other threads of the team (serial outside a parallel region). Explicit tasks rather than
    !> taskloops, which ifx 2025.2 miscompiles; sums are formed per block and added in block order.
    integer,parameter,private :: par_grain = 16384
    integer,parameter,private :: eig_minit = 3       !> Fewest Lanczos steps before the convergence test is trusted, warm start
    integer,parameter,private :: eig_minit_moved = 10 !> The same after a push off a saddle, when the start vector is mostly random
    integer,parameter,private :: abort_every = 10    !> Short-circuit: the mean is checked every this many iterations ...
    integer,parameter,private :: abort_minit = 20    !> ... from this iteration on (the first steps of a descent are the largest)
    real,parameter,private :: stall_gain = 0.9       !> Stall exit: progress means the best torque fell below this fraction of its value at the last progress

    contains

    !>-----------------------------------------
    !> Minimizes the energy starting from m0 and returns the final state in m.
    !> @param[in] heff routine returning the effective field at a state
    !> @param[in] energy routine returning the energy terms of the last evaluated state
    !> @param[in] m0 initial state (3n)
    !> @param[inout] m final state (3n)
    !> @param[in] n number of vectors
    !> @param[in] settings tolerances and scales, see MinimizerSettings
    !> @param[inout] result iterations, final torque and status
    !> @param[in] callback progress messages
    !> The remaining arguments are only used by the fallback and are passed straight to MagTense_ODE:
    !> the derivative routine fct, the thermal routine fct_thermal (never called, the fallback runs
    !> without a thermal field), the output times t, the ODE tolerances and the convergence settings.
    !>-----------------------------------------
    subroutine MagTense_Minimize( heff, energy, m0, m, n, settings, result, callback, &
                                  fct, fct_thermal, t, tol, thres_value, useCVODE, t_conv, conv_tol, callback_display )
    procedure(heff_fct) :: heff
    procedure(energy_fct) :: energy
    real,dimension(:),intent(in) :: m0
    real,dimension(:),intent(inout),target :: m
    integer,intent(in) :: n
    type(MinimizerSettings),intent(in) :: settings
    type(MinimizerResult),intent(inout) :: result
    procedure(callback_fct), pointer :: callback
    procedure(dydt_fct), pointer :: fct
    procedure(no_argument_fct), pointer :: fct_thermal
    real,dimension(:),intent(in) :: t, t_conv
    real,intent(in) :: tol, thres_value, conv_tol
    integer,intent(in) :: useCVODE, callback_display

    !The state and the gradient of the current and of the previous iterate change roles every
    !iteration instead of being copied: m_buf is the second state next to the argument m, g_a and
    !g_b the two gradients, and the pointers say which is which (see descend). The torque is not
    !kept: the step only needs its length, which is that of the gradient g = m x tq for a unit m.
    real,dimension(:),allocatable,target :: m_buf, g_a, g_b
    real,dimension(:),allocatable,target :: m_stall
    real,dimension(:),allocatable :: H, m_best, w, wk
    real,dimension(:),pointer :: g, g_prev
    real,dimension(:),allocatable :: t_out_fb
    real,dimension(:,:),allocatable :: y_fb
    real,dimension(n_hist) :: E_hist
    real,dimension(5) :: E4
    real :: E, E_best, tq_max, tq_rel, tq_best, tau, E_stop, lambda, umax
    real :: tq_stall, E_stall, tq_progress   !> stall exit: best torque of the descent, its energy, and the best at the last progress
    real :: tqc_max                          !> largest preconditioned torque c_i |tq_i| (the plain one without a preconditioner)
    real :: admix
    integer :: n_eig, n_minit
    logical :: eig_ok
    integer :: k, i_round, i_sc, n_iter_total, status, nt, n_display, k_cap, k_progress
    logical :: converged, stalled, aborted, stall_accepted, stall_best
    real :: dM_moved
    character*(256) :: prog_str

    allocate( H(3*n), m_buf(3*n), g_a(3*n), g_b(3*n) )
    !Only the random-nudge saddle check keeps a copy of the state it nudges
    if ( settings%saddle_check .eq. 1 ) allocate( m_best(3*n) )
    if ( settings%stall_window .gt. 0 ) allocate( m_stall(3*n) )
    g => g_a
    g_prev => g_b
    stall_accepted = .false.
    n_display = max( 1, settings%display_every )

    m = m0
    status = 2
    n_iter_total = 0
    tq_rel = 0.0
    aborted = .false.
    dM_moved = 0.0

    do i_round = 1, n_round_max

        k_cap = settings%maxiter
        E_stop = -huge(1.0)
        call startState()
        call descend( .true. )
        n_iter_total = n_iter_total + k
        if ( aborted ) exit

        if ( converged .and. settings%saddle_check .eq. 1 ) then
            !A vanishing torque also marks a saddle point, and a symmetric starting state - the
            !canonical vortex of standard problem 3, or a magnetization exactly antiparallel to the
            !field in a hysteresis loop - sits on one. Steepest descent then converges onto it
            !instead of falling off, which the time integration escapes only through rounding
            !noise. So the converged state is nudged by a small random rotation and relaxed again:
            !a minimum takes the nudge back and is kept as it was, a saddle lets the state fall to
            !a lower energy, which is then checked in the same way.
            !The perturbed descent is not run to convergence: a minimum is recognised by the energy
            !staying above the unperturbed value for n_saddle_iter iterations, a saddle by the energy
            !falling below it, which ends the trial descent at once.
            do i_sc = 1, n_saddle_max
                m_best = m
                E_best = E
                tq_best = tq_rel
                stall_best = stall_accepted
                call perturb( m, n, settings%saddle_pert )
                k_cap = n_saddle_iter
                E_stop = E_best - E_rise_rel * settings%E_scale
                call startState()
                call descend( .false. )
                n_iter_total = n_iter_total + k
                if ( aborted ) exit
                if ( E .lt. E_stop ) then
                    write(prog_str,'(A,ES10.3,A,I4,A)') 'Minimizer: saddle check lowered the energy by ', E_best - E, ' J after ', k, ' iterations, continuing'
                    call callback( trim(prog_str), -1 )
                    !Relax the escaped state to its minimum, then check that one as well
                    k_cap = settings%maxiter
                    E_stop = -huge(1.0)
                    call startState()
                    call descend( .true. )
                    n_iter_total = n_iter_total + k
                    if ( aborted .or. .not. converged ) exit
                else
                    !Back to the unperturbed minimum, whichever way the trial descent ended
                    m = m_best
                    E = E_best
                    tq_rel = tq_best
                    stall_accepted = stall_best
                    converged = .true.
                    exit
                endif
            end do
        endif

        if ( converged .and. settings%saddle_check .eq. 2 ) then
            !The rigorous version of the check above: the lowest eigenvalue of the energy Hessian in
            !the tangent space, from Lanczos on finite-difference Hessian products (one field
            !evaluation each). Positive means minimum. Negative means saddle, and the eigenvector is
            !the direction of steepest descent out of it, so the state is pushed along it and
            !relaxed again, then checked again.
            !The eigenvector is kept in result%eig_vec throughout: it comes in as the start vector
            !(the eigenvector of a similar state, e.g. the previous field; zero or not allocated
            !for a random one) and every check replaces it with the eigenvector it found. The
            !work arrays of the descent are free during a check and are lent to it: the previous
            !gradient, the second state, the field, and the best state of the stall exit (a work
            !array of its own without one).
            allocate( w(n) )
            if ( .not. allocated(m_stall) ) allocate( wk(3*n) )
            if ( allocated(settings%weights) ) then
                w = settings%weights * ( real(n) / sum(settings%weights) )
            else
                w = 1.0
            endif
            if ( allocated(settings%eig_start) ) result%eig_vec = settings%eig_start
            if ( allocated(result%eig_vec) ) then
                if ( size(result%eig_vec) .ne. 3*n ) deallocate( result%eig_vec )
            endif
            if ( .not. allocated(result%eig_vec) ) then
                allocate( result%eig_vec(3*n) )
                result%eig_vec = 0.0
            endif
            do i_sc = 1, n_saddle_max
                !The finite differences need the gradient at exactly this state, so it is evaluated
                !afresh rather than taken from the descent (one field evaluation).
                call heff( m, H )
                call gradientPass( m, H, n, g, tq_max, tqc_max )
                !Between neighbouring fields the handed-over eigenvector is close and a small random
                !admixture with a few steps suffices; after a push off a saddle the state has moved and
                !the search starts from an equal mix with more steps.
                if ( i_sc .eq. 1 ) then
                    admix = 0.1
                    n_minit = eig_minit
                else
                    admix = 1.0
                    n_minit = eig_minit_moved
                endif
                if ( allocated(m_stall) ) then
                    call lowestEigenpair( heff, m, g, n, w, settings%H_scale, settings%eig_tol, settings%eig_maxiter, &
                                          n_minit, admix, lambda, result%eig_vec, n_eig, eig_ok, callback, &
                                          g_prev, m_stall, m_buf, H )
                else
                    call lowestEigenpair( heff, m, g, n, w, settings%H_scale, settings%eig_tol, settings%eig_maxiter, &
                                          n_minit, admix, lambda, result%eig_vec, n_eig, eig_ok, callback, &
                                          g_prev, wk, m_buf, H )
                endif
                result%n_eig = result%n_eig + n_eig
                result%eig_min = lambda / settings%H_scale
                if ( .not. eig_ok ) then
                    write(prog_str,'(A,I4,A,ES10.3)') 'Minimizer: Hessian eigenvalue not converged in ', n_eig, ' steps, lambda/H ', lambda / settings%H_scale
                    call callback( trim(prog_str), -1 )
                endif
                if ( lambda .ge. -1.0e-2 * settings%eig_tol * settings%H_scale ) exit
                write(prog_str,'(A,ES10.3,A)') 'Minimizer: saddle, lowest Hessian eigenvalue ', lambda / settings%H_scale, ' H_scale, descending'
                call callback( trim(prog_str), -1 )
                !Push along the eigenvector so that the most displaced vector rotates by saddle_pert
                umax = sqrt( maxval( result%eig_vec(1:n)**2 + result%eig_vec(n+1:2*n)**2 + result%eig_vec(2*n+1:3*n)**2 ) )
                m = m + ( settings%saddle_pert / max( umax, tiny(1.0) ) ) * result%eig_vec
                call normalizeVectors( m, n )
                k_cap = settings%maxiter
                E_stop = -huge(1.0)
                call startState()
                call descend( .true. )
                n_iter_total = n_iter_total + k
                if ( aborted .or. .not. converged ) exit
            end do
            deallocate( w )
            if ( allocated(wk) ) deallocate( wk )
        endif
        if ( aborted ) exit

        if ( converged ) then
            if ( stall_accepted ) then
                status = 4
            else if ( i_round .eq. 1 ) then
                status = 0
            else
                status = 1
            endif
            exit
        endif

        if ( stalled ) then
            write(prog_str,'(A,I7,A,ES9.2)') 'Minimizer stalled after iter ', k, ', torque ', tq_rel
        else
            write(prog_str,'(A,I7,A,ES9.2)') 'Minimizer hit the iteration cap ', k, ', torque ', tq_rel
        endif
        call callback( trim(prog_str), -1 )

        if ( settings%fallback .eq. 0 .or. i_round .eq. n_round_max ) exit
        !A state that has already moved too far is not worth a time integration
        if ( abortCheck( m ) ) exit

        !Fall back to the ODE integration over the requested time window from the current state,
        !then try the minimizer again from where it ends up
        call callback( 'Falling back to LL time integration, then restarting the minimizer', -1 )
        nt = size( t )
        allocate( t_out_fb(nt), y_fb(3*n, nt) )
        call MagTense_ODE( fct, t, m, t_out_fb, y_fb, .false., fct_thermal, callback, &
                callback_display, tol, thres_value, useCVODE, t_conv, conv_tol )
        m = y_fb(:,nt)
        deallocate( t_out_fb, y_fb )
        if ( abortCheck( m ) ) exit
    end do

    if ( aborted ) then
        status = 3
        write(prog_str,'(A,ES9.2,A,ES9.2,A,I7,A)') 'Minimizer short-circuit: mean moved by ', dM_moved, &
            ' (limit ', settings%abort_dM, ') after ', n_iter_total, ' iterations; relaxation abandoned'
        call callback( trim(prog_str), -1 )
    endif

    result%n_iter = result%n_iter + n_iter_total
    result%torque = tq_rel
    result%status = status
    result%tau_last = tau

    deallocate( H, m_buf, g_a, g_b )
    if ( allocated(m_best) ) deallocate( m_best )
    if ( allocated(m_stall) ) deallocate( m_stall )

    contains

    !> Field, torque, energy and first step length at the current state m
    subroutine startState()
        call heff( m, H )
        !(tqc_max: the largest preconditioned torque, which bounds the first step below)
        call gradientPass( m, H, n, g, tq_max, tqc_max, settings%precond )
        call energy( E4 )
        E = sum( E4 )
        E_hist = E
        tq_rel = tq_max / settings%H_scale
        converged = tq_rel .lt. settings%tol
        stalled = .false.
        stall_accepted = .false.
        if ( settings%stall_window .gt. 0 ) then
            tq_stall = tq_rel
            tq_progress = tq_rel
            E_stall = E
            call copyVector( m, m_stall )
            k_progress = 0
        endif
        !The first step: rot_init on the most-torqued vector, unless the caller hands over the step
        !length of a previous, similar minimization - a start close to the minimum (the secant
        !predictor) has a torque far smaller than the curvature, and a fixed rotation overshoots it
        !With the preconditioner, vector i rotates by tau c_i |tq_i|, so the bounds use max c_i |tq_i|
        if ( settings%tau_init .gt. 0.0 ) then
            tau = min( settings%tau_init, settings%maxrot / max( tqc_max, tiny(1.0) ) )
        else
            tau = rot_init / max( tqc_max, tiny(1.0) )
        endif
        k = 0
    end subroutine startState

    !> The Barzilai-Borwein descent from the current state until converged, stalled or capped.
    !> With extend set, a descent that reaches the cap with its energy still falling gets another
    !> maxiter iterations, up to n_extend_max times. Falling means that a fraction extend_lows of
    !> the last quarter of maxiter iterations, and at least three, set a new lowest energy of the
    !> descent. This needs no energy scale: a descent sets new lows steadily however slowly it
    !> moves (5 % of the iterations next to the nucleation field of the hard-soft bilayer example),
    !> while energies that only scatter by the noise of the field evaluation set a new low about
    !> ln(N) times in N iterations, less than one in the last quarter. The energy and not the torque
    !> is the measure, because a state leaving a saddle first speeds up along the soft mode, so the
    !> torque grows before it falls, and the non-monotone iteration makes it jump by orders of
    !> magnitude.
    subroutine descend( extend )
        logical,intent(in) :: extend
        real :: E_ref, tau_cap, ss, sy, yy, E_low
        integer :: n_shrink, n_ext, w_ext, n_low
        real,dimension(:),pointer :: mc, mp, p_swap

        !mc is the current state and mp the previous one. The descent starts with the state in the
        !argument m and ends with it there: when the last iterate sits in m_buf it is copied back
        !once, after the loop.
        mc => m
        mp => m_buf

        n_ext = 0
        w_ext = max( 1, settings%maxiter / 4 )
        E_low = E
        n_low = 0
        do while ( .not. converged .and. k .lt. k_cap )
            k = k + 1
            !The current iterate becomes the previous one; the new one overwrites the one before that
            p_swap => mc
            mc => mp
            mp => p_swap
            p_swap => g
            g => g_prev
            g_prev => p_swap

            !Trial step, halved until the energy watchdog is satisfied
            n_shrink = 0
            do
                call cayleyUpdate( mp, g_prev, tau, n, mc, settings%precond )
                call heff( mc, H )
                call energy( E4 )
                E = sum( E4 )
                E_ref = maxval( E_hist )
                if ( E .le. E_ref + E_rise_rel * settings%E_scale ) exit
                if ( n_shrink .ge. n_shrink_max ) exit
                tau = 0.5 * tau
                n_shrink = n_shrink + 1
            end do
            if ( n_shrink .ge. n_shrink_max ) then
                !No step length lowers the energy: the gradient is not a descent direction to within
                !the noise of the field evaluation, so the state is at a saddle or the minimum is
                !resolved as well as the field precision allows
                stalled = .true.
                exit
            endif
            E_hist(1:n_hist-1) = E_hist(2:n_hist)
            E_hist(n_hist) = E
            if ( E .lt. E_stop ) exit

            !The gradient, the largest torques and the products of the next step length in one pass
            call gradientPass( mc, H, n, g, tq_max, tqc_max, settings%precond, mp, g_prev, ss, sy, yy )
            tq_rel = tq_max / settings%H_scale
            if ( tq_rel .lt. settings%tol ) then
                converged = .true.
                exit
            endif
            if ( k .ge. abort_minit .and. mod(k, abort_every) .eq. 0 ) then
                if ( abortCheck( mc ) ) exit
            endif

            if ( extend ) then
                if ( E .lt. E_low ) then
                    E_low = E
                    if ( k .gt. k_cap - w_ext ) n_low = n_low + 1
                endif
                if ( k .eq. k_cap ) then
                    if ( n_ext .lt. n_extend_max .and. n_low .ge. max( 3.0, extend_lows * w_ext ) ) then
                        n_ext = n_ext + 1
                        k_cap = k_cap + settings%maxiter
                        write(prog_str,'(A,ES9.2,A)') 'Minimizer at the iteration cap, torque ', tq_rel, ', energy falling, continuing'
                        call callback( trim(prog_str), -1 )
                    endif
                    n_low = 0
                endif
            endif

            !Stall exit: keep the best state of the descent. Only once that is within stall_mult * tol
            !does the stall clock run (far from the tolerance the largest torque can plateau for
            !thousands of iterations while the energy still falls, and the descent then converges
            !normally); when the best torque has not fallen by stall_gain for stall_window iterations
            !inside the band, the descent is stuck there and its best state is accepted.
            if ( settings%stall_window .gt. 0 ) then
                if ( tq_rel .lt. tq_stall ) then
                    tq_stall = tq_rel
                    E_stall = E
                    !The state is only read back by the exit below, which is not reached with the
                    !best torque outside the band, so it is not copied out there
                    if ( tq_rel .le. settings%stall_mult * settings%tol ) call copyVector( mc, m_stall )
                endif
                if ( tq_stall .gt. settings%stall_mult * settings%tol .or. tq_stall .lt. stall_gain * tq_progress ) then
                    tq_progress = tq_stall
                    k_progress = k
                endif
                if ( k - k_progress .ge. settings%stall_window ) then
                    write(prog_str,'(A,I7,A,ES9.2,A,F5.2,A)') 'Minimizer stuck after iter ', k, &
                        '; best state accepted, torque ', tq_stall, ' (', tq_stall / settings%tol, ' tol)'
                    call callback( trim(prog_str), -1 )
                    call copyVector( m_stall, mc )
                    E = E_stall
                    tq_rel = tq_stall
                    converged = .true.
                    stall_accepted = .true.
                    exit
                endif
            endif

            !Barzilai-Borwein step for the next iteration, alternating between the two rules (in the
            !metric of the preconditioner when there is one: ss = s.C^-1 s, yy = y.C y)
            if ( sy .gt. 0.0 .and. yy .gt. 0.0 ) then
                if ( mod(k,2) .eq. 0 ) then
                    tau = ss / sy
                else
                    tau = sy / yy
                endif
            else
                !Negative curvature along the step: grow the step and let the cap and the watchdog bound it
                tau = 2.0 * tau
            endif
            tau_cap = settings%maxrot / max( tqc_max, tiny(1.0) )
            tau = min( tau, tau_cap )

            !if ( mod(k, n_display) .eq. 0 ) then
            !    write(prog_str,'(A,I7,A,ES9.2,A,ES13.6)') 'Minimizer iter ', k, ' torque ', tq_rel, ' E [J] ', E
            !    call callback( trim(prog_str), -1 )
            !endif
        end do
        if ( .not. associated( mc, m ) ) call copyVector( mc, m )
    end subroutine descend

    !> Short-circuit test: has the weighted mean of the state x moved further than abort_dM from
    !> abort_ref? Sets aborted (and dM_moved) and returns it; always false when abort_dM is 0.
    logical function abortCheck( x )
        real,dimension(:),intent(in) :: x   !> The state to test
        real,dimension(3) :: mean
        abortCheck = .false.
        if ( settings%abort_dM .le. 0.0 ) return
        call stateMean( x, n, mean, settings%abort_w )
        dM_moved = sqrt( sum( (mean - settings%abort_ref)**2 ) )
        aborted = dM_moved .gt. settings%abort_dM
        abortCheck = aborted
    end function abortCheck

    end subroutine MagTense_Minimize

    !>-----------------------------------------
    !> Renormalizes every vector of m to unit length
    !>-----------------------------------------
    subroutine normalizeVectors( m, n )
    real,dimension(:),intent(inout) :: m
    integer,intent(in) :: n
    real,dimension(:),allocatable :: nrm
    allocate( nrm(n) )
    nrm = sqrt( m(1:n)**2 + m(n+1:2*n)**2 + m(2*n+1:3*n)**2 )
    m(1:n)       = m(1:n) / nrm
    m(n+1:2*n)   = m(n+1:2*n) / nrm
    m(2*n+1:3*n) = m(2*n+1:3*n) / nrm
    deallocate( nrm )
    end subroutine normalizeVectors

    !>-----------------------------------------
    !> Removes from every v_i its component along the unit vector m_i
    !>-----------------------------------------
    subroutine projectTangent( m, v, n )
    real,dimension(:),intent(in) :: m
    real,dimension(:),intent(inout) :: v
    integer,intent(in) :: n
    real,dimension(:),allocatable :: c
    allocate( c(n) )
    c = m(1:n) * v(1:n) + m(n+1:2*n) * v(n+1:2*n) + m(2*n+1:3*n) * v(2*n+1:3*n)
    v(1:n)       = v(1:n)       - c * m(1:n)
    v(n+1:2*n)   = v(n+1:2*n)   - c * m(n+1:2*n)
    v(2*n+1:3*n) = v(2*n+1:3*n) - c * m(2*n+1:3*n)
    deallocate( c )
    end subroutine projectTangent

    !>-----------------------------------------
    !> An orthonormal basis e1, e2 of the plane perpendicular to the unit vector (mx, my, mz):
    !> e1 is the normalised cross product with the coordinate axis that m is least aligned with,
    !> e2 = m x e1. Depends on m only, so packing and unpacking at the same state agree.
    !>-----------------------------------------
    pure subroutine tangentBasis( mx, my, mz, e1, e2 )
    real,intent(in) :: mx, my, mz
    real,dimension(3),intent(out) :: e1, e2
    real :: s

    if ( abs(mx) .le. abs(my) .and. abs(mx) .le. abs(mz) ) then
        s = sqrt( my**2 + mz**2 )
        e1 = (/ 0.0, -mz / s, my / s /)            ! x cross m
    else if ( abs(my) .le. abs(mz) ) then
        s = sqrt( mx**2 + mz**2 )
        e1 = (/ mz / s, 0.0, -mx / s /)            ! y cross m
    else
        s = sqrt( mx**2 + my**2 )
        e1 = (/ -my / s, mx / s, 0.0 /)            ! z cross m
    endif
    e2 = (/ my * e1(3) - mz * e1(2), mz * e1(1) - mx * e1(3), mx * e1(2) - my * e1(1) /)
    end subroutine tangentBasis

    !>-----------------------------------------
    !> Coordinates c of the vectors v (3n layout) in the tangent bases of the unit vectors m:
    !> c(i) = v_i . e1_i and c(n+i) = v_i . e2_i. The component of v_i along m_i is dropped, so
    !> this is also the projection onto the tangent space.
    !>-----------------------------------------
    subroutine tangentPack( m, v, n, c )
    real,dimension(:),intent(in) :: m, v
    integer,intent(in) :: n
    real,dimension(:),intent(out) :: c
    real,dimension(3) :: e1, e2
    integer :: i

    do i = 1, n
        call tangentBasis( m(i), m(n+i), m(2*n+i), e1, e2 )
        c(i)   = e1(1) * v(i) + e1(2) * v(n+i) + e1(3) * v(2*n+i)
        c(n+i) = e2(1) * v(i) + e2(2) * v(n+i) + e2(3) * v(2*n+i)
    end do
    end subroutine tangentPack

    !>-----------------------------------------
    !> The tangent vectors v (3n layout) with the coordinates c of tangentPack
    !>-----------------------------------------
    subroutine tangentUnpack( m, c, n, v )
    real,dimension(:),intent(in) :: m, c
    integer,intent(in) :: n
    real,dimension(:),intent(out) :: v
    real,dimension(3) :: e1, e2
    integer :: i, cb, lo, hi

    do cb = 1, nBlocks( n )
        lo = (cb-1) * par_grain + 1
        hi = min( cb * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, e1, e2)
        do i = lo, hi
            call tangentBasis( m(i), m(n+i), m(2*n+i), e1, e2 )
            v(i)     = c(i) * e1(1) + c(n+i) * e2(1)
            v(n+i)   = c(i) * e1(2) + c(n+i) * e2(2)
            v(2*n+i) = c(i) * e1(3) + c(n+i) * e2(3)
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine tangentUnpack

    !>-----------------------------------------
    !> tangentUnpack for coordinates in the storage precision of the Lanczos vectors
    !>-----------------------------------------
    subroutine tangentUnpackStored( m, c, n, v )
    real,dimension(:),intent(in) :: m
    real(lanczos_kind),dimension(:),intent(in) :: c
    integer,intent(in) :: n
    real,dimension(:),intent(out) :: v
    real,dimension(3) :: e1, e2
    real :: c1, c2
    integer :: i, cb, lo, hi

    do cb = 1, nBlocks( n )
        lo = (cb-1) * par_grain + 1
        hi = min( cb * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, e1, e2, c1, c2)
        do i = lo, hi
            call tangentBasis( m(i), m(n+i), m(2*n+i), e1, e2 )
            c1 = c(i)
            c2 = c(n+i)
            v(i)     = c1 * e1(1) + c2 * e2(1)
            v(n+i)   = c1 * e1(2) + c2 * e2(2)
            v(2*n+i) = c1 * e1(3) + c2 * e2(3)
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine tangentUnpackStored

    !>-----------------------------------------
    !> One pass in blocks over the new Lanczos vector rt (tangent coordinates): with do_pack it
    !> is first set to the tangent coordinates of Kv (see tangentPack), then c1 times the stored
    !> vector i1 and c2 times the stored vector i2 are subtracted (skipped for an index of 0),
    !> and the weighted inner product of the result with the stored vector i_dot is returned,
    !> or with itself for i_dot = 0. Doing the subtraction of one Gram-Schmidt step and the
    !> product of the next in the same pass halves the passes over the basis.
    !>-----------------------------------------
    subroutine lanczosSweep( m, Kv, w, n, V, rt, do_pack, i1, c1, i2, c2, i_dot, dot )
    real,dimension(:),intent(in) :: m, Kv, w
    integer,intent(in) :: n, i1, i2, i_dot
    real(lanczos_kind),dimension(:,:),intent(in) :: V
    real,dimension(:),intent(inout) :: rt
    logical,intent(in) :: do_pack
    real,intent(in) :: c1, c2
    real,intent(out) :: dot
    real,dimension(:),allocatable :: part
    real,dimension(3) :: e1, e2
    real :: s
    integer :: p, cb, nb, lo, hi

    nb = nBlocks( n )
    allocate( part(nb) )
    do cb = 1, nb
        lo = (cb-1) * par_grain + 1
        hi = min( cb * par_grain, n )
        !$omp task default(shared) firstprivate(cb, lo, hi) private(p, e1, e2, s)
        if ( do_pack ) then
            do p = lo, hi
                call tangentBasis( m(p), m(n+p), m(2*n+p), e1, e2 )
                rt(p)   = e1(1) * Kv(p) + e1(2) * Kv(n+p) + e1(3) * Kv(2*n+p)
                rt(n+p) = e2(1) * Kv(p) + e2(2) * Kv(n+p) + e2(3) * Kv(2*n+p)
            end do
        endif
        if ( i1 .gt. 0 ) then
            do p = lo, hi
                rt(p)   = rt(p)   - c1 * V(p,i1)
                rt(n+p) = rt(n+p) - c1 * V(n+p,i1)
            end do
        endif
        if ( i2 .gt. 0 ) then
            do p = lo, hi
                rt(p)   = rt(p)   - c2 * V(p,i2)
                rt(n+p) = rt(n+p) - c2 * V(n+p,i2)
            end do
        endif
        s = 0.0
        if ( i_dot .gt. 0 ) then
            do p = lo, hi
                s = s + w(p) * ( V(p,i_dot) * rt(p) + V(n+p,i_dot) * rt(n+p) )
            end do
        else
            do p = lo, hi
                s = s + w(p) * ( rt(p)**2 + rt(n+p)**2 )
            end do
        endif
        part(cb) = s
        !$omp end task
    end do
    !$omp taskwait
    dot = sum( part )
    deallocate( part )
    end subroutine lanczosSweep

    !>-----------------------------------------
    !> Stores rt / beta as column col of the Lanczos basis
    !>-----------------------------------------
    subroutine lanczosStore( rt, beta, n, V, col )
    real,dimension(:),intent(in) :: rt
    real,intent(in) :: beta
    integer,intent(in) :: n, col
    real(lanczos_kind),dimension(:,:),intent(inout) :: V
    integer :: p, cb, lo, hi

    do cb = 1, nBlocks( 2*n )
        lo = (cb-1) * par_grain + 1
        hi = min( cb * par_grain, 2*n )
        !$omp task default(shared) firstprivate(lo, hi) private(p)
        do p = lo, hi
            V(p,col) = real( rt(p) / beta, lanczos_kind )
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine lanczosStore

    !>-----------------------------------------
    !> rt = sum_i z(i) V(:,i) over the first nv columns of the Lanczos basis, in double precision
    !>-----------------------------------------
    subroutine lanczosCombine( V, z, nv, n, rt )
    real(lanczos_kind),dimension(:,:),intent(in) :: V
    real,dimension(:),intent(in) :: z
    integer,intent(in) :: nv, n
    real,dimension(:),intent(out) :: rt
    integer :: p, i, cb, lo, hi

    do cb = 1, nBlocks( 2*n )
        lo = (cb-1) * par_grain + 1
        hi = min( cb * par_grain, 2*n )
        !$omp task default(shared) firstprivate(lo, hi) private(p, i)
        do p = lo, hi
            rt(p) = 0.0
        end do
        do i = 1, nv
            do p = lo, hi
                rt(p) = rt(p) + z(i) * V(p,i)
            end do
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine lanczosCombine

    !>-----------------------------------------
    !> Thick restart of a full Lanczos basis of nv vectors: its first k columns become the Ritz
    !> vectors V Z(:,idx(1:k)), formed in place row by row, and column k+1 the next Lanczos
    !> vector rt / beta.
    !>-----------------------------------------
    subroutine lanczosRestart( V, Z, idx, k, nv, n, rt, beta )
    real(lanczos_kind),dimension(:,:),intent(inout) :: V
    real,dimension(:,:),intent(in) :: Z
    integer,dimension(:),intent(in) :: idx
    integer,intent(in) :: k, nv, n
    real,dimension(:),intent(in) :: rt
    real,intent(in) :: beta
    real,dimension(eig_basis) :: row
    real :: s
    integer :: p, i, q, cb, lo, hi

    do cb = 1, nBlocks( 2*n )
        lo = (cb-1) * par_grain + 1
        hi = min( cb * par_grain, 2*n )
        !$omp task default(shared) firstprivate(lo, hi) private(p, i, q, s, row)
        do p = lo, hi
            do q = 1, nv
                row(q) = V(p,q)
            end do
            do i = 1, k
                s = 0.0
                do q = 1, nv
                    s = s + row(q) * Z(q,idx(i))
                end do
                V(p,i) = real( s, lanczos_kind )
            end do
            V(p,k+1) = real( rt(p) / beta, lanczos_kind )
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine lanczosRestart

    !>-----------------------------------------
    !> Hessian-vector product in field units at the state m, for a tangent displacement v,
    !>     (K v)_i = -P_i (A v)_i + (m_i . H_i) v_i,
    !> i.e. the linearised negative field plus the curvature of the sphere, obtained from one field
    !> evaluation as the one-sided difference of the gradient g = m x (m x H),
    !>     K v = P [ g(m + eps v) - g(m) ] / eps,
    !> with eps chosen so that the most displaced vector rotates by eig_step. The difference also
    !> covers a nonlinear (cubic) anisotropy, which a product with the field operator would not.
    !> g0 is the gradient at m, which the caller already has.
    !>-----------------------------------------
    subroutine hessianProduct( heff, m, g0, v, n, Kv, m1, H1, w, vKv )
    procedure(heff_fct) :: heff
    real,dimension(:),intent(in) :: m, g0, v
    integer,intent(in) :: n
    real,dimension(:),intent(out) :: Kv
    real,dimension(:),intent(inout) :: m1, H1        !> Work arrays (3n): the displaced state and its field
    real,dimension(:),intent(in) :: w                !> Weight of every vector in the inner product (n)
    real,intent(out) :: vKv                          !> The weighted inner product of v and K v
    real,dimension(:),allocatable :: part
    real :: eps, vmax, tqmax, tqcmax, s, d
    integer :: i, c, nb, lo, hi

    nb = nBlocks( n )
    allocate( part(nb) )
    do c = 1, nb
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(c, lo, hi) private(i, s)
        s = 0.0
        do i = lo, hi
            s = max( s, v(i)**2 + v(n+i)**2 + v(2*n+i)**2 )
        end do
        part(c) = s
        !$omp end task
    end do
    !$omp taskwait
    vmax = sqrt( maxval( part ) )
    if ( vmax .le. tiny(1.0) ) then
        Kv = 0.0
        vKv = 0.0
        deallocate( part )
        return
    endif
    eps = eig_step / vmax
    !The displaced state, renormalised
    do c = 1, nb
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, s)
        do i = lo, hi
            m1(i)     = m(i)     + eps * v(i)
            m1(n+i)   = m(n+i)   + eps * v(n+i)
            m1(2*n+i) = m(2*n+i) + eps * v(2*n+i)
            s = sqrt( m1(i)**2 + m1(n+i)**2 + m1(2*n+i)**2 )
            m1(i)     = m1(i) / s
            m1(n+i)   = m1(n+i) / s
            m1(2*n+i) = m1(2*n+i) / s
        end do
        !$omp end task
    end do
    !$omp taskwait
    call heff( m1, H1 )
    !The gradient at m1 is written straight into Kv, which then becomes the difference quotient,
    !projected onto the tangent space of m
    call gradientPass( m1, H1, n, Kv, tqmax, tqcmax )
    do c = 1, nb
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(c, lo, hi) private(i, s, d)
        s = 0.0
        do i = lo, hi
            Kv(i)     = ( Kv(i)     - g0(i) ) / eps
            Kv(n+i)   = ( Kv(n+i)   - g0(n+i) ) / eps
            Kv(2*n+i) = ( Kv(2*n+i) - g0(2*n+i) ) / eps
            d = m(i) * Kv(i) + m(n+i) * Kv(n+i) + m(2*n+i) * Kv(2*n+i)
            Kv(i)     = Kv(i)     - d * m(i)
            Kv(n+i)   = Kv(n+i)   - d * m(n+i)
            Kv(2*n+i) = Kv(2*n+i) - d * m(2*n+i)
            s = s + w(i) * ( v(i) * Kv(i) + v(n+i) * Kv(n+i) + v(2*n+i) * Kv(2*n+i) )
        end do
        part(c) = s
        !$omp end task
    end do
    !$omp taskwait
    vKv = sum( part )
    deallocate( part )
    end subroutine hessianProduct

    !>-----------------------------------------
    !> Lowest eigenpair of the energy Hessian at the state m, restricted to the tangent space, by
    !> the Lanczos iteration with the matrix-free products of hessianProduct. K is self-adjoint in
    !> the inner product weighted with w_i = Ms_i V_i (mean 1), so the Lanczos vectors are
    !> orthonormalised in that product, with full reorthogonalisation. V holds the Lanczos vectors
    !> in the tangent coordinates of each vector, in lanczos_kind (see tangentPack). The
    !> eigenvalues are those of the energy Hessian divided by mu0 Ms_i V_i, in field units, and
    !> have the same signs: lambda > 0 means minimum, lambda < 0 saddle, with u the direction of
    !> steepest descent out of it. Converged when the residual beta_j |y_j| falls below
    !> eig_tol * H_scale or the Krylov space is exhausted; ok is false when maxit steps did not
    !> get there (lambda and u are then the best available Ritz pair).
    !> The basis holds at most eig_basis vectors. When it is full and more steps are wanted, it is
    !> restarted with the eig_keep lowest Ritz vectors (thick restart, Wu and Simon 2000): these
    !> and the next Lanczos vector span a space in which the projected Hessian is the diagonal of
    !> the kept Ritz values bordered by one row and column, and the iteration continues from
    !> there. A check that needs no more than eig_basis steps is not affected.
    !> r, Kv, m1 and H1 are work arrays of 3n the caller lends.
    !>-----------------------------------------
    subroutine lowestEigenpair( heff, m, g0, n, w, H_scale, eig_tol, maxit, minit, admix, lambda, u, n_iter, ok, callback, &
                                r, Kv, m1, H1 )
    procedure(heff_fct) :: heff
    real,dimension(:),intent(in) :: m, g0, w
    integer,intent(in) :: n, maxit, minit   !> minit: fewest steps before the convergence test is trusted
    real,intent(in) :: H_scale, eig_tol, admix   !> admix: weight of a random vector added to the (unit) start vector
    real,intent(out) :: lambda
    real,dimension(:),intent(inout) :: u   !> in: start vector (zero for random), out: eigenvector
    integer,intent(out) :: n_iter
    logical,intent(out) :: ok
    procedure(callback_fct), pointer :: callback
    real,dimension(:),intent(inout) :: r, Kv, m1, H1
    character*(256) :: prog_str

    real(lanczos_kind),dimension(:,:),allocatable :: V   !> Lanczos vectors in tangent coordinates (2n x nb)
    real,dimension(:,:),allocatable :: T, Tw, Z
    real,dimension(:),allocatable :: rt, ev
    integer,dimension(:),allocatable :: idx
    real :: nrm, resid, c, c_next, c_prev, lambda_prev, alpha, beta
    integer :: j, jb, i, p, q, jmin, nb, n_kept, k, i_prev

    !r: the start vector, then the current Lanczos vector in 3n; rt: the new one in tangent coordinates
    !T: the Hessian projected on the basis (tridiagonal until a restart)
    nb = max( 2, min( maxit, eig_basis ) )
    allocate( V(2*n, nb), rt(2*n), T(nb,nb) )
    T = 0.0
    ok = .false.
    lambda = 0.0
    n_iter = 0

    !Start vector: the one handed over, projected onto the tangent space and normalised, plus a
    !random tangent vector of weight admix so that every mode is represented - Lanczos only finds
    !the lowest eigenvalue if the start vector has a component along its eigenvector, and the
    !eigenvector of a neighbouring state need not have one when the state has changed much.
    r = u
    call projectTangent( m, r, n )
    nrm = sqrt( wdot( r, r ) )
    if ( nrm .gt. 1.0e-3 ) then
        r = r / nrm
    else
        r = 0.0
    endif
    call random_number( Kv )
    Kv = 2.0 * Kv - 1.0
    call projectTangent( m, Kv, n )
    nrm = sqrt( wdot( Kv, Kv ) )
    if ( nrm .gt. tiny(1.0) ) r = r + max( admix, merge( 1.0, 0.0, sum(r**2) .eq. 0.0 ) ) * Kv / nrm
    nrm = sqrt( wdot( r, r ) )
    u = 0.0
    lambda_prev = huge(1.0)
    if ( nrm .le. tiny(1.0) ) then
        deallocate( V, rt, T )
        return
    endif
    call tangentPack( m, r, n, rt )
    call lanczosStore( rt, nrm, n, V, 1 )

    jb = 1       !Column of the current Lanczos vector
    n_kept = 0   !Ritz vectors the last restart kept in the columns before it
    do j = 1, maxit
        !The product is taken with the stored vector itself, so that alpha and the recurrence refer
        !to exactly the vector the basis holds
        call tangentUnpackStored( m, V(:,jb), n, r )
        call hessianProduct( heff, m, g0, r, n, Kv, m1, H1, w, alpha )
        T(jb,jb) = alpha
        !The new vector in tangent coordinates (packing drops the normal component, i.e. it is
        !also the projection onto the tangent space) less the three-term recurrence; right after
        !a restart it couples to every kept Ritz vector instead, which the reorthogonalisation
        !takes out. Then Gram-Schmidt against the whole basis: each pass subtracts the
        !component along one vector and forms the product with the next (see lanczosSweep).
        i_prev = 0
        c_prev = 0.0
        if ( jb .gt. n_kept + 1 ) then
            i_prev = jb - 1
            c_prev = T(jb-1,jb)
        endif
        call lanczosSweep( m, Kv, w, n, V, rt, .true., jb, alpha, i_prev, c_prev, 1, c )
        do i = 1, jb
            call lanczosSweep( m, Kv, w, n, V, rt, .false., i, c, 0, 0.0, merge( i+1, 0, i .lt. jb ), c_next )
            c = c_next
        end do
        beta = sqrt( c )

        !Lowest eigenpair of the projected Hessian
        allocate( Tw(jb,jb), Z(jb,jb), ev(jb) )
        Tw = T(1:jb,1:jb)
        call jacobiEigen( Tw, jb, ev, Z )
        jmin = minloc( ev, 1 )
        lambda = ev(jmin)
        resid = beta * abs( Z(jb,jmin) )
        n_iter = j
        if ( eig_debug ) then
            write(prog_str,'(A,I4,A,ES12.4,A,ES12.4,A,ES12.4)') 'Lanczos ', j, ' lambda/H ', lambda / H_scale, ' resid/H ', resid / H_scale, ' beta/H ', beta / H_scale
            call callback( trim(prog_str), -1 )
        endif
        !Bauer-Fike: the true eigenvalue lies within resid of the Ritz value, so this bounds the
        !relative error of lambda by eig_tol, with an absolute floor near lambda = 0. The Krylov
        !space is exhausted when beta vanishes (a single vector has only two tangent directions).
        !At least minit steps, and the lowest Ritz value must have stopped falling (it decreases
        !monotonically with j), so that a start vector that happens to be an eigenvector of a
        !higher mode is not accepted on its own residual.
        if ( ( j .ge. minit .and. resid .lt. eig_tol * max( abs(lambda), 1.0e-2 * H_scale ) .and. &
               lambda_prev - lambda .lt. eig_tol * max( abs(lambda), 1.0e-2 * H_scale ) ) .or. &
             beta .le. 1.0e-12 * max( H_scale, abs(lambda) ) ) ok = .true.
        lambda_prev = lambda
        if ( ok .or. j .eq. maxit ) then
            !Ritz vector of the lowest eigenvalue, summed in tangent coordinates in double precision
            call lanczosCombine( V, Z(:,jmin), jb, n, rt )
            call tangentUnpack( m, rt, n, u )
            deallocate( Tw, Z, ev )
            exit
        endif
        if ( jb .lt. nb ) then
            T(jb,jb+1) = beta
            T(jb+1,jb) = beta
            call lanczosStore( rt, beta, n, V, jb+1 )
            jb = jb + 1
        else
            !The basis is full: keep the k lowest Ritz vectors, formed in place row by row, and
            !put the next Lanczos vector after them
            k = max( 1, min( eig_keep, nb - 1 ) )
            allocate( idx(nb) )
            do i = 1, nb
                idx(i) = i
            end do
            do i = 1, k
                q = i - 1 + minloc( ev(idx(i:nb)), 1 )
                p = idx(i)
                idx(i) = idx(q)
                idx(q) = p
            end do
            call lanczosRestart( V, Z, idx, k, nb, n, rt, beta )
            T = 0.0
            do i = 1, k
                T(i,i) = ev(idx(i))
                T(i,k+1) = beta * Z(nb,idx(i))
                T(k+1,i) = T(i,k+1)
            end do
            deallocate( idx )
            n_kept = k
            jb = k + 1
        endif
        deallocate( Tw, Z, ev )
    end do
    deallocate( V, rt, T )

    contains

        !> Inner product weighted per vector with w
        real function wdot( a, b )
        real,dimension(:),intent(in) :: a, b
        wdot = sum( w * ( a(1:n) * b(1:n) + a(n+1:2*n) * b(n+1:2*n) + a(2*n+1:3*n) * b(2*n+1:3*n) ) )
        end function wdot

    end subroutine lowestEigenpair

    !>-----------------------------------------
    !> Eigenvalues ev and eigenvectors (the columns of Z) of the symmetric matrix A by cyclic Jacobi
    !> rotations. A is destroyed. Meant for the small Lanczos tridiagonal, not for large matrices.
    !>-----------------------------------------
    subroutine jacobiEigen( A, n, ev, Z )
    integer,intent(in) :: n
    real,dimension(n,n),intent(inout) :: A
    real,dimension(n),intent(out) :: ev
    real,dimension(n,n),intent(out) :: Z
    integer :: sweep, p, q, k
    real :: off, diag, theta, t, c, s, tau, apq, app, aqq, akp, akq, zkp, zkq

    Z = 0.0
    do k = 1, n
        Z(k,k) = 1.0
    end do
    do sweep = 1, 100
        off = 0.0
        diag = 0.0
        do p = 1, n
            diag = diag + A(p,p)**2
            do q = p+1, n
                off = off + A(p,q)**2
            end do
        end do
        if ( off .le. 1.0e-30 * max( diag, tiny(1.0) ) ) exit
        do p = 1, n-1
            do q = p+1, n
                apq = A(p,q)
                if ( abs(apq) .le. tiny(1.0) ) cycle
                theta = ( A(q,q) - A(p,p) ) / ( 2.0 * apq )
                t = sign( 1.0, theta ) / ( abs(theta) + sqrt( theta**2 + 1.0 ) )
                c = 1.0 / sqrt( t**2 + 1.0 )
                s = t * c
                tau = s / ( 1.0 + c )
                app = A(p,p)
                aqq = A(q,q)
                A(p,p) = app - t * apq
                A(q,q) = aqq + t * apq
                A(p,q) = 0.0
                A(q,p) = 0.0
                do k = 1, n
                    if ( k .ne. p .and. k .ne. q ) then
                        akp = A(k,p)
                        akq = A(k,q)
                        A(k,p) = akp - s * ( akq + tau * akp )
                        A(k,q) = akq + s * ( akp - tau * akq )
                        A(p,k) = A(k,p)
                        A(q,k) = A(k,q)
                    endif
                    zkp = Z(k,p)
                    zkq = Z(k,q)
                    Z(k,p) = zkp - s * ( zkq + tau * zkp )
                    Z(k,q) = zkq + s * ( zkp - tau * zkq )
                end do
            end do
        end do
    end do
    do k = 1, n
        ev(k) = A(k,k)
    end do
    end subroutine jacobiEigen

    !>-----------------------------------------
    !> Rotates every vector by a random angle of the order of pert [rad] and renormalizes. Uses the
    !> intrinsic generator, so the sequence follows whatever seeding the caller has done.
    !>-----------------------------------------
    subroutine perturb( m, n, pert )
    real,dimension(:),intent(inout) :: m
    integer,intent(in) :: n
    real,intent(in) :: pert
    real,dimension(:),allocatable :: r, nrm
    real,dimension(3) :: r0

    !A common tilt of all vectors, which is smooth and cheap to relax back, plus a ten times
    !smaller independent tilt of every vector, which reaches unstable modes that are orthogonal to
    !a uniform one by symmetry
    allocate( r(3*n), nrm(n) )
    call random_number( r0 )
    call random_number( r )
    m(1:n)       = m(1:n)       + pert * ( 2.0 * r0(1) - 1.0 )
    m(n+1:2*n)   = m(n+1:2*n)   + pert * ( 2.0 * r0(2) - 1.0 )
    m(2*n+1:3*n) = m(2*n+1:3*n) + pert * ( 2.0 * r0(3) - 1.0 )
    m = m + 0.1 * pert * ( 2.0 * r - 1.0 )
    nrm = sqrt( m(1:n)**2 + m(n+1:2*n)**2 + m(2*n+1:3*n)**2 )
    m(1:n)       = m(1:n) / nrm
    m(n+1:2*n)   = m(n+1:2*n) / nrm
    m(2*n+1:3*n) = m(2*n+1:3*n) / nrm
    deallocate( r, nrm )
    end subroutine perturb

    !>-----------------------------------------
    !> One pass over the state after a field evaluation: the descent direction g = m x (m x H) of
    !> every vector in the (3n) layout of m, the largest torque tq_max = max |m_i x H_i| and the
    !> largest rotation rate of a step, tqc_max = max pc(i) |m_i x H_i| with the diagonal
    !> preconditioner pc (equal to tq_max without one).
    !> With m_prev and g_prev, the state and the gradient of the previous iterate, the pass also
    !> returns the inner products of the Barzilai-Borwein step lengths, ss = |s|^2, sy = s.y and
    !> yy = |y|^2 with s = m - m_prev and y = g - g_prev; with pc they are taken in its metric,
    !> ss = s.C^-1 s and yy = y.C y. The arrays are several times larger than the caches, so the
    !> cost of the minimizer's own work is the number of passes over them, and this is the only
    !> one per iteration besides the step itself.
    !>-----------------------------------------
    subroutine gradientPass( m, H, n, g, tq_max, tqc_max, pc, m_prev, g_prev, ss, sy, yy )
    real,dimension(:),intent(in) :: m, H
    integer,intent(in) :: n
    real,dimension(:),intent(out) :: g
    real,intent(out) :: tq_max, tqc_max
    real,dimension(:),intent(in),optional :: pc, m_prev, g_prev
    real,intent(out),optional :: ss, sy, yy
    integer :: i, c, nb, lo, hi
    real :: tx, ty, tz, gx, gy, gz, t2, w, sx, s_y, sz, yx, y_y, yz
    real,dimension(:,:),allocatable :: part
    logical :: has_pc, has_prev

    has_pc = present( pc )
    has_prev = present( m_prev )
    nb = nBlocks( n )
    allocate( part(5,nb) )
    do c = 1, nb
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(c, lo, hi) private(i, tx, ty, tz, gx, gy, gz, t2, w, sx, s_y, sz, yx, y_y, yz)
        part(:,c) = 0.0
        w = 1.0
        do i = lo, hi
            tx = m(n+i) * H(2*n+i) - m(2*n+i) * H(n+i)
            ty = m(2*n+i) * H(i) - m(i) * H(2*n+i)
            tz = m(i) * H(n+i) - m(n+i) * H(i)
            gx = m(n+i) * tz - m(2*n+i) * ty
            gy = m(2*n+i) * tx - m(i) * tz
            gz = m(i) * ty - m(n+i) * tx
            g(i)     = gx
            g(n+i)   = gy
            g(2*n+i) = gz
            t2 = tx**2 + ty**2 + tz**2
            part(1,c) = max( part(1,c), t2 )
            if ( has_pc ) then
                w = pc(i)
                part(2,c) = max( part(2,c), w**2 * t2 )
            endif
            if ( has_prev ) then
                sx  = m(i)     - m_prev(i)
                s_y = m(n+i)   - m_prev(n+i)
                sz  = m(2*n+i) - m_prev(2*n+i)
                yx  = gx - g_prev(i)
                y_y = gy - g_prev(n+i)
                yz  = gz - g_prev(2*n+i)
                part(3,c) = part(3,c) + ( sx * sx + s_y * s_y + sz * sz ) / w
                part(4,c) = part(4,c) + sx * yx + s_y * y_y + sz * yz
                part(5,c) = part(5,c) + ( yx * yx + y_y * y_y + yz * yz ) * w
            endif
        end do
        !$omp end task
    end do
    !$omp taskwait
    tq_max = sqrt( maxval( part(1,:) ) )
    if ( has_pc ) then
        tqc_max = sqrt( maxval( part(2,:) ) )
    else
        tqc_max = tq_max
    endif
    if ( present(ss) ) ss = sum( part(3,:) )
    if ( present(sy) ) sy = sum( part(4,:) )
    if ( present(yy) ) yy = sum( part(5,:) )
    deallocate( part )
    end subroutine gradientPass

    !>-----------------------------------------
    !> The sphere-preserving descent step
    !>     m1 = ( (1 - tau^2 |g|^2 / 4) m0 - tau g ) / (1 + tau^2 |g|^2 / 4),   g = m0 x (m0 x H),
    !> which is the exact solution of the midpoint rule m1 = m0 - (tau/2) (m0 + m1) x tq with the
    !> torque tq = m0 x H: |g| = |tq| for a unit m0, so the torque itself is not needed. Every vector
    !> is rotated about its own torque axis by the angle 2 atan(tau |tq|/2), and |m1| = |m0| to
    !> rounding because g is perpendicular to m0.
    !> With the diagonal preconditioner pc (n), vector i takes the step tau * pc(i) instead.
    !>-----------------------------------------
    subroutine cayleyUpdate( m0, g, tau, n, m1, pc )
    real,dimension(:),intent(in) :: m0, g
    real,intent(in) :: tau
    integer,intent(in) :: n
    real,dimension(:),intent(out) :: m1
    real,dimension(:),intent(in),optional :: pc
    integer :: i, c, lo, hi
    real :: q, denom, ti
    logical :: has_pc

    has_pc = present( pc )
    do c = 1, nBlocks( n )
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(lo, hi) private(i, q, denom, ti)
        do i = lo, hi
            ti = tau
            if ( has_pc ) ti = tau * pc(i)
            q = 0.25 * ti**2 * ( g(i)**2 + g(n+i)**2 + g(2*n+i)**2 )
            denom = 1.0 / ( 1.0 + q )
            m1(i)     = ( (1.0 - q) * m0(i)     - ti * g(i) )     * denom
            m1(n+i)   = ( (1.0 - q) * m0(n+i)   - ti * g(n+i) )   * denom
            m1(2*n+i) = ( (1.0 - q) * m0(2*n+i) - ti * g(2*n+i) ) * denom
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine cayleyUpdate

    !>-----------------------------------------
    !> dst = src, in blocks
    !>-----------------------------------------
    subroutine copyVector( src, dst )
    real,dimension(:),intent(in) :: src
    real,dimension(:),intent(inout) :: dst
    integer :: i, c, lo, hi

    do c = 1, nBlocks( size(src) )
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, size(src) )
        !$omp task default(shared) firstprivate(lo, hi) private(i)
        do i = lo, hi
            dst(i) = src(i)
        end do
        !$omp end task
    end do
    !$omp taskwait
    end subroutine copyVector

    !>-----------------------------------------
    !> The mean of the n vectors of the state x (3n layout), weighted with w (n, taken to sum to
    !> one) when it is given and plain otherwise. Summed per block and then over the blocks.
    !>-----------------------------------------
    subroutine stateMean( x, n, mean, w )
    real,dimension(:),intent(in) :: x
    integer,intent(in) :: n
    real,dimension(3),intent(out) :: mean
    real,dimension(:),intent(in),optional :: w
    real,dimension(:,:),allocatable :: part
    integer :: i, c, nb, lo, hi
    logical :: has_w

    has_w = present( w )
    nb = nBlocks( n )
    allocate( part(3,nb) )
    do c = 1, nb
        lo = (c-1) * par_grain + 1
        hi = min( c * par_grain, n )
        !$omp task default(shared) firstprivate(c, lo, hi) private(i)
        part(:,c) = 0.0
        if ( has_w ) then
            do i = lo, hi
                part(1,c) = part(1,c) + w(i) * x(i)
                part(2,c) = part(2,c) + w(i) * x(n+i)
                part(3,c) = part(3,c) + w(i) * x(2*n+i)
            end do
        else
            do i = lo, hi
                part(1,c) = part(1,c) + x(i)
                part(2,c) = part(2,c) + x(n+i)
                part(3,c) = part(3,c) + x(2*n+i)
            end do
        endif
        !$omp end task
    end do
    !$omp taskwait
    mean(1) = sum( part(1,:) )
    mean(2) = sum( part(2,:) )
    mean(3) = sum( part(3,:) )
    if ( .not. has_w ) mean = mean / real(n)
    deallocate( part )
    end subroutine stateMean

    !> Number of blocks of par_grain entries that n entries are split into
    pure integer function nBlocks( n )
    integer,intent(in) :: n
    nBlocks = max( 1, (n + par_grain - 1) / par_grain )
    end function nBlocks

end module EnergyMinimizer
