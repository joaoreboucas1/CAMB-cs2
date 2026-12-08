
    module DarkEnergyFluid
    use DarkEnergyInterface
    use results
    use constants
    use classes
    implicit none

    type, extends(TDarkEnergyEqnOfState) :: TDarkEnergyFluid
        !comoving sound speed is always exactly 1 for quintessence
        !(otherwise assumed constant, though this is almost certainly unrealistic)
    contains
    procedure :: ReadParams => TDarkEnergyFluid_ReadParams
    procedure, nopass :: PythonClass => TDarkEnergyFluid_PythonClass
    procedure, nopass :: SelfPointer => TDarkEnergyFluid_SelfPointer
    procedure :: Init =>TDarkEnergyFluid_Init
    procedure :: PerturbedStressEnergy => TDarkEnergyFluid_PerturbedStressEnergy
    procedure :: PerturbationEvolve => TDarkEnergyFluid_PerturbationEvolve
    end type TDarkEnergyFluid

    !Example implementation of fluid model using specific analytic form
    !(approximate effective axion fluid model from arXiv:1806.10608, with c_s^2=1 if n=infinity (w_n=1))
    !This is an example, it's not supposed to be a rigorous model!  (not very well tested)
    type, extends(TDarkEnergyModel) :: TAxionEffectiveFluid
        real(dl) :: w_n = 1._dl !Effective equation of state when oscillating
        real(dl) :: fde_zc = 0._dl ! energy density fraction at a_c (not the same as peak dark energy fraction)
        real(dl) :: zc  !transition redshift (scale factor a_c)
        real(dl) :: theta_i = const_pi/2 !Initial value
        !om is Omega of the early DE component today (assumed to be negligible compared to omega_lambda)
        !omL is the lambda component of the total dark energy omega
        real(dl), private :: a_c, pow, om, omL, acpow, freq, n !cached internally
    contains
    procedure :: ReadParams =>  TAxionEffectiveFluid_ReadParams
    procedure, nopass :: PythonClass => TAxionEffectiveFluid_PythonClass
    procedure, nopass :: SelfPointer => TAxionEffectiveFluid_SelfPointer
    procedure :: Init => TAxionEffectiveFluid_Init
    procedure :: w_de => TAxionEffectiveFluid_w_de
    procedure :: grho_de => TAxionEffectiveFluid_grho_de
    procedure :: PerturbedStressEnergy => TAxionEffectiveFluid_PerturbedStressEnergy
    procedure :: PerturbationEvolve => TAxionEffectiveFluid_PerturbationEvolve
    end type TAxionEffectiveFluid

    contains


    subroutine TDarkEnergyFluid_ReadParams(this, Ini)
    use IniObjects
    class(TDarkEnergyFluid) :: this
    class(TIniFile), intent(in) :: Ini

    call this%TDarkEnergyEqnOfState%ReadParams(Ini)
    this%cs2_0 = Ini%Read_Double('cs2_0', 1.d0)

    end subroutine TDarkEnergyFluid_ReadParams


    function TDarkEnergyFluid_PythonClass()
    character(LEN=:), allocatable :: TDarkEnergyFluid_PythonClass

    TDarkEnergyFluid_PythonClass = 'DarkEnergyFluid'

    end function TDarkEnergyFluid_PythonClass

    subroutine TDarkEnergyFluid_SelfPointer(cptr,P)
    use iso_c_binding
    Type(c_ptr) :: cptr
    Type (TDarkEnergyFluid), pointer :: PType
    class (TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TDarkEnergyFluid_SelfPointer

    function get_alpha_K(a, State, alpha_B, DE) result(alpha_K)
        real(dl), intent(in) :: a
        class(TCAMBdata), intent(in), target :: State
        real(dl), intent(in) :: alpha_B
        class(TDarkEnergyEqnOfState), intent(inout) :: DE
        real(dl) :: alpha_K
        real(dl) :: grho_de, grho_tot, w_de

        select type(State)
        class is (CAMBData)
            if (State%CP%alpha_K_parametrization .eq. 0) then
                ! Constant
                alpha_K = State%CP%alpha_K_0
                return
            else if (State%CP%alpha_K_parametrization .eq. 1) then
                ! Omega_DE
                call DE%BackgroundDensityAndPressure(State%grhov, a, grho_de)
                grho_tot = State%grho_no_de(a)/(a**2) + grho_de
                alpha_K = State%CP%alpha_K_0*grho_de/grho_tot/State%Omega_DE
            else if (State%CP%alpha_K_parametrization .eq. 2) then
                ! Quintessence
                call DE%BackgroundDensityAndPressure(State%grhov, a, grho_de, w_de)
                grho_tot = State%grho_no_de(a)/(a**2) + grho_de
                alpha_K = State%CP%alpha_K_0*(grho_de/grho_tot)*(1 + w_de)/DE%get_cs2_at_a(a)
            else if (State%CP%alpha_K_parametrization .eq. 3) then
                ! Cubic Galileon Self-Accelerating
                call DE%BackgroundDensityAndPressure(State%grhov, a, grho_de)
                grho_tot = State%grho_no_de(a)/(a**2) + grho_de
                alpha_K = State%CP%alpha_K_0*6.0*State%Omega_de/(grho_tot/State%grhocrit/a**2)**2.0
            else if (State%CP%alpha_K_parametrization .eq. 4) then
                ! Proportional to \alpha_B
                alpha_K = State%CP%alpha_K_0*3.0*alpha_B
            end if
        end select
    end function get_alpha_K

    subroutine MG_grho_gpres_tot(a, State, DE, grho_tot, gpres_tot, grho_de, w_de)
        ! Total 8*pi*G*a^2*rho and 8*pi*G*a^2*p, plus DE density and equation of state
        real(dl), intent(in) :: a
        class(CAMBdata), intent(in) :: State
        class(TDarkEnergyEqnOfState), intent(inout) :: DE
        real(dl), intent(out) :: grho_tot, gpres_tot, grho_de, w_de
        real(dl) :: gpres_nu, grho_nu, grhormass_t
        integer :: nu_i

        ! NOTE: in CAMB convention, grho = 8*pi*G*a^2*rho
        call DE%BackgroundDensityAndPressure(State%grhov, a, grho_de, w_de)
        grho_tot = State%grho_no_de(a)/a**2 + grho_de

        gpres_tot = 0.0

        if (State%CP%Num_Nu_Massive > 0) then
            do nu_i = 1, State%CP%nu_mass_eigenstates
                grhormass_t=State%grhormass(nu_i)/a**2
                ! NOTE: ThermalNuBack%rho_P returns ratios of rho and P with respect to the massless nu case
                call ThermalNuBack%rho_P(a*State%nu_masses(nu_i), grho_nu, gpres_nu)
                gpres_tot = gpres_tot + gpres_nu*grhormass_t
            end do
        end if

        gpres_tot = gpres_tot + (State%grhog + State%grhornomass)/3.0_dl/a**2
        gpres_tot = gpres_tot + w_de*grho_de
    end subroutine MG_grho_gpres_tot

    function MG_mu_p(a, alpha_B, c_sN2, State, DE) result(mu_p)
        ! mu_p from Cataneo+2024 eq. (D5) with alpha_M = 0, converted to CAMB units:
        ! mu_p = 9/4*{ [2 c_sN2 + alpha_B(alpha_B-2)](1+w_tot) + 2 alpha_B a^2/grho_tot dP/dlna }, P = gpres_tot/a^2
        real(dl), intent(in) :: a, alpha_B, c_sN2
        class(CAMBdata), intent(in) :: State
        class(TDarkEnergyEqnOfState), intent(inout) :: DE
        real(dl) :: mu_p
        real(dl), parameter :: h = 1e-4_dl
        real(dl) :: grho_tot, gpres_tot, grho_de, w_de, gpres_plus, gpres_minus, dP_dlna, dummy

        call MG_grho_gpres_tot(a, State, DE, grho_tot, gpres_tot, grho_de, w_de)
        call MG_grho_gpres_tot(a*exp(h), State, DE, dummy, gpres_plus, grho_de, w_de)
        call MG_grho_gpres_tot(a*exp(-h), State, DE, dummy, gpres_minus, grho_de, w_de)
        dP_dlna = (gpres_plus/(a*exp(h))**2 - gpres_minus/(a*exp(-h))**2)/(2.0_dl*h)

        mu_p = 2.25_dl*((2.0_dl*c_sN2 + alpha_B*(alpha_B - 2.0_dl))*(1.0_dl + gpres_tot/grho_tot) &
                        + 2.0_dl*alpha_B*a**2*dP_dlna/grho_tot)
    end function MG_mu_p

    function dalpha_B_dloga(a, alpha_B, alpha_K, State, DE) result(dalpha_B)
        real(dl), intent(in) :: a, alpha_B, alpha_K
        real(dl) :: dalpha_B
        class(TDarkEnergyEqnOfState), intent(inout) :: DE
        class(TCAMBdata), intent(inout), target :: State
        real(dl) :: w_de, grho_tot, grho_de, gpres_tot, w_tot, d_lnH_d_lna

        select type(State)
        class is (CAMBData)
        call MG_grho_gpres_tot(a, State, DE, grho_tot, gpres_tot, grho_de, w_de)

        w_tot = gpres_tot/grho_tot
        ! print *, "At a = ", a, "w_tot = ", w_tot, "\n"
        d_lnH_d_lna = -1.5*(1 + w_tot)

        ! cs2*(alpha_K + 1.5*alpha_B**2) + 0.5*alpha_B**2 - alpha_B*(d_lnH_d_lna + 1) - 3*(1 + wde)*rhode/rhotot
        dalpha_B =  DE%get_cs2_at_a(a)*(alpha_K + 1.5_dl*alpha_B**2) \
                    + 0.5*alpha_B**2 \
                    - alpha_B*(d_lnH_d_lna + 1.0) \
                    - 3*(1 + w_de)*grho_de/grho_tot
        end select
    end function dalpha_B_dloga

    subroutine MG_FillTables(DE, State)
    ! Populates the background tables of alpha_B, alpha_K, mu, c_sN2 and mu_p (shared by Fluid and PPF)
    class(TDarkEnergyEqnOfState), intent(inout) :: DE
    class(TCAMBdata), intent(inout), target :: State
    real(dl), parameter :: a_ini = 1e-5, alpha_B_ini = 0d0
    real(dl) :: a, dalpha_B, dlog_a, D_kin
    integer :: i, j

    ! JVR MOD BEGIN: populating array of alpha_B, alpha_K and log_a
    select type(State)
    class is (CAMBData)
        if (State%CP%use_cs2) then
            State%CP%log_a(1)   = log(a_ini)
            State%CP%alpha_B(1) = alpha_B_ini
            State%CP%alpha_K(1) = get_alpha_K(a_ini, State, alpha_B_ini, DE)
            D_kin = State%CP%alpha_K(1) + 1.5_dl*State%CP%alpha_B(1)**2
            if (State%CP%alpha_B(1) .eq. 0) then
                State%CP%mu(1) = 1.0_dl
            else if (D_kin .eq. 0) then
                State%CP%mu(1) = 1.0e20 ! Some absurd value to throw off anything
            else
                State%CP%mu(1) = 1.0_dl + State%CP%alpha_B(1)**(2) \
                                          / (2.0_dl*DE%get_cs2_at_a(a)*D_kin)
            end if
            State%CP%c_sN2(1) = DE%get_cs2_at_a(a_ini)*D_kin
            State%CP%mu_p(1)  = MG_mu_p(a_ini, State%CP%alpha_B(1), State%CP%c_sN2(1), State, DE)
            dlog_a = -State%CP%log_a(1)/(alpha_B_len-1)
            do i = 1, alpha_B_len-1
                if (abs(State%CP%alpha_B(i)) > 1e6) then
                    ! JVR NOTE: for many cases, \alpha_B just diverges (i.e. becomes too big and positive)
                    ! This is not a problem since \mu has a well-defined limit when \alpha_B -> \inf
                    ! In practice, I enforce this with the threshold defined above in the `if` statement
                    ! And then I just fill the rest of the arrays with the last values and break out of the integration loop
                    do j = i, alpha_B_len
                        State%CP%log_a(j)   = State%CP%log_a(1) + (j-1)*dlog_a
                        State%CP%alpha_B(j) = State%CP%alpha_B(i)
                        State%CP%alpha_K(j) = get_alpha_K(exp(State%CP%log_a(j)), State, State%CP%alpha_B(i), DE)
                        State%CP%mu(j)      = State%CP%mu(i)
                        a = exp(State%CP%log_a(j))
                        State%CP%c_sN2(j)   = DE%get_cs2_at_a(a)*(State%CP%alpha_K(j) + 1.5_dl*State%CP%alpha_B(j)**2)
                        State%CP%mu_p(j)    = MG_mu_p(a, State%CP%alpha_B(j), State%CP%c_sN2(j), State, DE)
                    end do
                    exit
                end if
                a = exp(State%CP%log_a(i))

                dalpha_B = dalpha_B_dloga(a, State%CP%alpha_B(i), State%CP%alpha_K(i), State, DE)
                State%CP%log_a(i+1) = State%CP%log_a(i) + dlog_a
                State%CP%alpha_B(i+1) = State%CP%alpha_B(i) + dalpha_B*dlog_a
                State%CP%alpha_K(i+1) = get_alpha_K(a, State, State%CP%alpha_B(i+1), DE)
                D_kin = State%CP%alpha_K(i+1) + 1.5_dl*State%CP%alpha_B(i+1)**2
                if (State%CP%alpha_B(i+1) .eq. 0) then
                    State%CP%mu(i+1) = 1.0_dl
                else if (D_kin .eq. 0) then
                    State%CP%mu(i+1) = 1.0e20 ! Some absurd value to throw off anything
                else
                    State%CP%mu(i+1) = 1.0_dl + State%CP%alpha_B(i+1)**(2) \
                                            / (2.0_dl*DE%get_cs2_at_a(a)*D_kin)
                end if
                State%CP%c_sN2(i+1) = DE%get_cs2_at_a(exp(State%CP%log_a(i+1)))*D_kin
                State%CP%mu_p(i+1)  = MG_mu_p(exp(State%CP%log_a(i+1)), State%CP%alpha_B(i+1), &
                                              State%CP%c_sN2(i+1), State, DE)
            end do
            ! JVR NOTE: ghost-free condition D_kin = alpha_K + 1.5*alpha_B**2 > 0 (Bellini & Sawicki 2014)
            if (any(State%CP%alpha_K + 1.5_dl*State%CP%alpha_B**2 < 0)) then
                call GlobalError('Unstable MG model: D_kin = alpha_K + 1.5*alpha_B**2 < 0 (ghost instability).', &
                                 error_darkenergy)
            end if
            ! JVR NOTE: if mu_p and c_sN2 have opposite signs, the denominator mu_p + (k/aH)^2 c_sN2
            ! of Cataneo+2024 eq. (31a) vanishes at some k, so mu has a pole and the evolution fails
            if (.not. State%CP%use_qsa .and. any(State%CP%mu_p*State%CP%c_sN2 < 0)) then
                call GlobalError('Scale-dependent mu (use_qsa=False) has a pole: mu_p/c_sN2 < 0 ' // &
                                 '(Cataneo+2024 eq. 31a). Use use_qsa=True or different MG parameters.', &
                                 error_darkenergy)
            end if
        end if
    end select
    ! JVR MOD END

    end subroutine MG_FillTables

    subroutine TDarkEnergyFluid_Init(this, State)
    use classes
    use results
    class(TDarkEnergyFluid), intent(inout) :: this
    class(TCAMBdata), intent(inout), target :: State

    call this%TDarkEnergyEqnOfState%Init(State)

    if (this%is_cosmological_constant) then
        this%num_perturb_equations = 0
    else
        if (this%use_tabulated_w) then
            if (any(this%equation_of_state%F<-1) .and. any(this%equation_of_state%F>-1)) &
                error stop 'Fluid dark energy model does not allow w crossing -1'
        elseif (this%wa/=0 .and. &
            ((1+this%w_lam < -1.e-6_dl) .or. 1+this%w_lam + this%wa < -1.e-6_dl)) then
            error stop 'Fluid dark energy model does not allow w crossing -1'
        end if
        this%num_perturb_equations = 2
    end if

    ! JVR MOD BEGIN: populating array of alpha_B, alpha_K and log_a
    call MG_FillTables(this, State)
    ! JVR MOD END

    end subroutine TDarkEnergyFluid_Init


    subroutine TDarkEnergyFluid_PerturbedStressEnergy(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TDarkEnergyFluid), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe, dgqe
    real(dl), intent(in) ::  a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1
    real(dl), intent(in) :: ay(*)
    real(dl), intent(inout) :: ayprime(*)
    integer, intent(in) :: w_ix

    if (this%no_perturbations) then
        dgrhoe=0
        dgqe=0
    else
        dgrhoe = ay(w_ix) * grhov_t
        dgqe = ay(w_ix + 1) * grhov_t * (1 + w)
    end if
    end subroutine TDarkEnergyFluid_PerturbedStressEnergy


    subroutine TDarkEnergyFluid_PerturbationEvolve(this, ayprime, w, w_ix, &
        a, adotoa, k, z, y)
    class(TDarkEnergyFluid), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:)
    real(dl), intent(in) :: a, adotoa, w, k, z, y(:)
    integer, intent(in) :: w_ix
    real(dl) Hv3_over_k, loga, ca2

    Hv3_over_k =  3*adotoa* y(w_ix + 1) / k
    ca2 = w
    !density perturbation
    ayprime(w_ix) = -3 * adotoa * (this%get_cs2_at_a(a) - w) *  (y(w_ix) + (1 + w) * Hv3_over_k) &
        -  (1 + w) * k * y(w_ix + 1) - (1 + w) * k * z
    if (this%use_tabulated_w) then
        !account for derivatives of w
        loga = log(a)
        if (loga > this%equation_of_state%Xmin_interp .and. loga < this%equation_of_state%Xmax_interp) then
            ayprime(w_ix) = ayprime(w_ix) - adotoa*this%equation_of_state%Derivative(loga)* Hv3_over_k
        end if
    elseif (this%wa/=0) then
        ayprime(w_ix) = ayprime(w_ix) + Hv3_over_k*this%wa*adotoa*a
    end if
    !velocity
    if (abs(w+1) > 1e-6) then
        ayprime(w_ix + 1) = -adotoa * (1 - 3 * this%get_cs2_at_a(a)) * y(w_ix + 1) + &
            k * this%get_cs2_at_a(a) * y(w_ix) / (1 + w)
    else
        ayprime(w_ix + 1) = 0
    end if

    end subroutine TDarkEnergyFluid_PerturbationEvolve



    subroutine TAxionEffectiveFluid_ReadParams(this, Ini)
    use IniObjects
    class(TAxionEffectiveFluid) :: this
    class(TIniFile), intent(in) :: Ini

    call this%TDarkEnergyModel%ReadParams(Ini)
    if (Ini%HasKey('AxionEffectiveFluid_a_c')) then
        error stop 'AxionEffectiveFluid inputs changed to AxionEffectiveFluid_fde_zc and AxionEffectiveFluid_zc'
    end if
    this%w_n  = Ini%Read_Double('AxionEffectiveFluid_w_n')
    this%fde_zc  = Ini%Read_Double('AxionEffectiveFluid_fde_zc')
    this%zc  = Ini%Read_Double('AxionEffectiveFluid_zc')
    call Ini%Read('AxionEffectiveFluid_theta_i', this%theta_i)

    end subroutine TAxionEffectiveFluid_ReadParams


    function TAxionEffectiveFluid_PythonClass()
    character(LEN=:), allocatable :: TAxionEffectiveFluid_PythonClass

    TAxionEffectiveFluid_PythonClass = 'AxionEffectiveFluid'
    end function TAxionEffectiveFluid_PythonClass

    subroutine TAxionEffectiveFluid_SelfPointer(cptr,P)
    use iso_c_binding
    Type(c_ptr) :: cptr
    Type (TAxionEffectiveFluid), pointer :: PType
    class (TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TAxionEffectiveFluid_SelfPointer

    subroutine TAxionEffectiveFluid_Init(this, State)
    use classes
    class(TAxionEffectiveFluid), intent(inout) :: this
    class(TCAMBdata), intent(inout), target :: State
    real(dl) :: grho_rad, F, p, mu, xc, n

    select type(State)
    class is (CAMBdata)
        this%is_cosmological_constant = this%fde_zc==0
        this%pow = 3*(1+this%w_n)
        this%a_c = 1/(1+this%zc)
        this%acpow = this%a_c**this%pow
        !Omega in early de at z=0
        this%om = 2*this%fde_zc/(1-this%fde_zc)*&
            (State%grho_no_de(this%a_c)/this%a_c**4/State%grhocrit + State%Omega_de)/(1 + 1/this%acpow)
        this%omL = State%Omega_de - this%om !Omega_de is total dark energy density today
        this%num_perturb_equations = 2
        if (this%w_n < 0.9999) then
            ! n <> infinity
            !get (very) approximate result for sound speed parameter; arXiv:1806.10608  Eq 30 (but mu may not exactly agree with what they used)
            n = nint((1+this%w_n)/(1-this%w_n))
            !Assume radiation domination, standard neutrino model; H0 factors cancel
            grho_rad = (kappa/c**2*4*sigma_boltz/c**3*State%CP%tcmb**4*Mpc**2*(1+default_nnu*7._dl/8*(4._dl/11)**(4._dl/3)))
            xc = this%a_c**2/2/sqrt(grho_rad/3)
            F=7./8
            p=1./2
            mu = 1/xc*(1-cos(this%theta_i))**((1-n)/2.)*sqrt((1-F)*(6*p+2)*this%theta_i/n/sin(this%theta_i))
            this%freq =  mu*(1-cos(this%theta_i))**((n-1)/2.)* &
                sqrt(const_pi)*Gamma((n+1)/(2.*n))/Gamma(1+0.5/n)*2.**(-(n**2+1)/(2.*n))*3.**((1./n-1)/2)*this%a_c**(-6./(n+1)+3) &
                *( this%a_c**(6*n/(n+1.))+1)**(0.5*(1./n-1))
            this%n = n
        end if
    end select

    end subroutine TAxionEffectiveFluid_Init


    function TAxionEffectiveFluid_w_de(this, a)
    class(TAxionEffectiveFluid) :: this
    real(dl) :: TAxionEffectiveFluid_w_de
    real(dl), intent(IN) :: a
    real(dl) :: rho, apow, acpow

    apow = a**this%pow
    acpow = this%acpow
    rho = this%omL+ this%om*(1+acpow)/(apow+acpow)
    TAxionEffectiveFluid_w_de = this%om*(1+acpow)/(apow+acpow)**2*(1+this%w_n)*apow/rho - 1

    end function TAxionEffectiveFluid_w_de

    function TAxionEffectiveFluid_grho_de(this, a)  !relative density (8 pi G a^4 rho_de /grhov)
    class(TAxionEffectiveFluid) :: this
    real(dl) :: TAxionEffectiveFluid_grho_de, apow
    real(dl), intent(IN) :: a

    if(a == 0.d0)then
        TAxionEffectiveFluid_grho_de = 0.d0
    else
        apow = a**this%pow
        TAxionEffectiveFluid_grho_de = (this%omL*(apow+this%acpow)+this%om*(1+this%acpow))*a**4 &
            /((apow+this%acpow)*(this%omL+this%om))
    endif

    end function TAxionEffectiveFluid_grho_de

    subroutine TAxionEffectiveFluid_PerturbationEvolve(this, ayprime, w, w_ix, &
        a, adotoa, k, z, y)
    class(TAxionEffectiveFluid), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:)
    real(dl), intent(in) :: a, adotoa, w, k, z, y(:)
    integer, intent(in) :: w_ix
    real(dl) Hv3_over_k, deriv, apow, acpow, cs2, fac

    if (this%w_n < 0.9999) then
        fac = 2*a**(2-6*this%w_n)*this%freq**2
        cs2 = (fac*(this%n-1) + k**2)/(fac*(this%n+1) + k**2)
    else
        cs2 = 1
    end if
    apow = a**this%pow
    acpow = this%acpow
    Hv3_over_k =  3*adotoa* y(w_ix + 1) / k
    ! dw/dlog a/(1+w)
    deriv  = (acpow**2*(this%om+this%omL)+this%om*acpow-apow**2*this%omL)*this%pow &
        /((apow+acpow)*(this%omL*(apow+acpow)+this%om*(1+acpow)))
    !density perturbation
    ayprime(w_ix) = -3 * adotoa * (cs2 - w) *  (y(w_ix) + Hv3_over_k) &
        -   k * y(w_ix + 1) - (1 + w) * k * z  - adotoa*deriv* Hv3_over_k
    !(1+w)v
    ayprime(w_ix + 1) = -adotoa * (1 - 3 * cs2 - deriv) * y(w_ix + 1) + &
        k * cs2 * y(w_ix)

    end subroutine TAxionEffectiveFluid_PerturbationEvolve


    subroutine TAxionEffectiveFluid_PerturbedStressEnergy(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TAxionEffectiveFluid), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe, dgqe
    real(dl), intent(in) :: a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1
    real(dl), intent(in) :: ay(*)
    real(dl), intent(inout) :: ayprime(*)
    integer, intent(in) :: w_ix

    dgrhoe = ay(w_ix) * grhov_t
    dgqe = ay(w_ix + 1) * grhov_t

    end subroutine TAxionEffectiveFluid_PerturbedStressEnergy

    end module DarkEnergyFluid
