module mod_ext
  implicit none
  private

  public:: calc_frozen_exhaust, get_thermo_reference_properties, get_mass_fractions, calc_frozen_properties

contains

  subroutine calc_frozen_exhaust(cea, T, cp, gamma, mu, k, Pr)
    use mod_constants, only: R0
    use mod_types, only: CEA_Core_Problem, CEA_Point
    use mod_cea, only: calc_thermo_properties

    class(CEA_Core_Problem), intent(in):: cea
    real(8), intent(in):: T  !< [K]
    real(8), intent(out), optional:: cp  !< [kJ/(kg·K)]
    real(8), intent(out), optional:: gamma  !< [-]
    real(8), intent(out), optional:: mu  !< [µPa·s]
    real(8), intent(out), optional:: k  !< [W/(m·K)]
    real(8), intent(out), optional:: Pr  !< [-]

    real(8):: cp_tmp, mu_tmp, k_tmp, Pr_tmp
    type(CEA_Point), pointer:: pfz

    if (.not. cea%Rkt) then
       write(0, *) '[ERROR] subroutine calc_frozen_exhaust: only for Rocket problem.'
       if (present(cp)) cp = 0
       if (present(gamma)) gamma = 0
       if (present(mu)) mu = 0
       if (present(k)) k = 0
       if (present(Pr)) Pr = 0
       error stop
    end if

    if (.not. cea%Froz) then
       write(0, *) '[ERROR] subroutine calc_frozen_exhaust: frozen option is false.'
       error stop
    end if

    if (.not. cea%Trnspt) then
       write(0, *) '[ERROR] subroutine calc_frozen_exhaust: transport option is false.'
       error stop
    end if

    pfz => cea%points(cea%iOF, cea%Nfz)

    call calc_frozen_transport_properties(cea, T, cp_tmp, mu_tmp, k_tmp, Pr_tmp)

    if (present(cp)) cp = cp_tmp

    if (present(gamma)) gamma = cp_tmp / (cp_tmp - R0 * 1d-3 / pfz%Wm)

    if (present(mu)) mu = mu_tmp
    if (present(k)) k = k_tmp
    if (present(Pr)) Pr = Pr_tmp

    return
  end subroutine calc_frozen_exhaust


  subroutine get_thermo_reference_properties(cea, name, M, T_ref, h0_ref)
    use mod_types, only: CEA_Core_Problem, ThermoProperty
    use mod_functions, only: calc_enthalpy
    use mod_constants, only: stderr, R0

    class(CEA_Core_Problem), intent(in):: cea
    character(*), intent(in):: name
    real(8), intent(out):: M
    real(8), intent(out):: T_ref
    real(8), intent(out):: h0_ref

    integer:: i
    type(ThermoProperty), pointer:: th

    M = 0
    T_ref = 0
    h0_ref = 0

    if (.not. associated(cea%thermo_properties)) then
#ifndef NDEBUG
       write(stderr, *) '[WARNING] subroutine get_thermo_reference_properties: ' &
            // 'cea%thermo_properties is not associated (Case = ).', cea%Case
#endif
       return
    end if

    do i = 1, size(cea%thermo_properties)
       th => cea%thermo_properties(i)

       if (th%name == name .or. th%name == '*' // name) then
          if (th%type == 1) then
             M = th%mwt
             T_ref = 298.15d0
             h0_ref = calc_enthalpy(th%thermo(:, 1), T_ref, log(T_ref), cea%legacy_mode) * R0 * 1d-3 * T_ref

          else if (th%type == 3) then
             M = th%mwt
             T_ref = th%tl(1)
             h0_ref = th%thermo(1, 1)

          else
             write(0, *) '[ERROR] subroutine get_thermo_reference_properties: Not implemented yet for type = ', th%type
          end if
       end if
    end do

    return
  end subroutine get_thermo_reference_properties


  subroutine calc_frozen_transport_properties(cea, T, cp, mu, k, Pr)
    use mod_constants, only: R0
    use mod_types, only: CEA_Core_Problem, maxTr, maxNgc
    use mod_cea, only: TRANIN_core, calc_frozen_transport_mixture

    class(CEA_Core_Problem), intent(in):: cea
    real(8), intent(in):: T
    real(8), intent(out):: cp, mu, k, Pr

    integer:: Nm, Nms, Nr, Ind(maxTr), inds(maxTr)
    real(8):: Cprr(maxTr), Con(maxTr), Wmol(maxTr), Xs(maxTr)
    real(8):: xss(maxTr), wmols(maxTr)
    real(8):: Stc(maxTr, maxTr), Eta(maxTr, maxTr)
    real(8):: En(maxNgc)

    real(8):: cpr, vis, confro, wtmol

    call TRANIN_core(cea, cea%Nfz, T, Nm, Nms, Nr, Ind, inds, Cprr, Con, Wmol, Xs, xss, wmols, Stc, Eta, En)

    call calc_frozen_transport_mixture(Nm, Xs, Wmol, Cprr, Con, Eta, cpr, vis, confro, wtmol)

    cp = R0 * cpr * 1d-3  ! [kJ/(kg·K)]
    mu = vis / 10  ! [µPa·s]
    k = confro * 1d-4  ! [W/(m·K)]

    Pr = 1d-3 * mu * cp / k

    return
  end subroutine calc_frozen_transport_properties


  function get_mass_fractions(cea, iOF, ipt) result(X)
    use mod_types, only: CEA_Core_Problem

    class(CEA_Core_Problem), intent(in):: cea
    integer, intent(in):: iOF
    integer, intent(in):: ipt
    real(8):: X(cea%Ngc)

    integer:: j

    do concurrent (j = 1:cea%Ngc)
       X(j) = cea%points(iOF, ipt)%En(j) * cea%Mw(j)
    end do

    return
  end function get_mass_fractions


  subroutine calc_frozen_properties(cea, T, X, cp, gamma, mu, k, Pr)
    use mod_constants, only: stderr, R0
    use mod_types, only: CEA_Core_Problem, maxTr, maxNgc
    use mod_cea, only: TRANIN_core, calc_frozen_transport_mixture

    class(CEA_Core_Problem), intent(in):: cea
    real(8), intent(in):: T  !< [K]
    real(8), intent(in):: X(cea%Ngc)
    real(8), intent(out), optional:: cp  !< [kJ/(kg·K)]
    real(8), intent(out), optional:: gamma  !< [-]
    real(8), intent(out), optional:: mu  !< [µPa·s]
    real(8), intent(out), optional:: k  !< [W/(m·K)]
    real(8), intent(out), optional:: Pr  !< [-]

    integer:: Nm, Nms, Nr, Ind(maxTr), inds(maxTr)
    real(8):: Cprr(maxTr), Con(maxTr), Wmol(maxTr), Xs(maxTr)
    real(8):: xss(maxTr), wmols(maxTr)
    real(8):: Stc(maxTr, maxTr), Eta(maxTr, maxTr)
    real(8):: En(maxNgc)

    real(8):: cpr_tmp, cp_tmp, gamma_tmp
    real(8):: vis_tmp, mu_tmp, confro_tmp, k_tmp, Pr_tmp
    real(8):: wtmol

    if (.not. cea%Rkt) then
       write(stderr, *) '[ERROR] subroutine calc_frozen_properties: only for Rocket problem.'
       error stop
    end if

    if (.not. cea%Froz) then
       write(stderr, *) '[ERROR] subroutine calc_frozen_properties: frozen option is false.'
       error stop
    end if

    if (.not. cea%Trnspt) then
       write(stderr, *) '[ERROR] subroutine calc_frozen_properties: transport option is false.'
       error stop
    end if

#ifndef NDEBUG
    if (any(X(1:cea%Ng) < 0)) then
       write(stderr, *) '[WARNING] subroutine calc_frozen_properties: negative mass fraction is given.'
    end if
#endif

    En(:) = 0

    where (cea%Mw(1:cea%Ng) > 0)
       En(1:cea%Ng) = X(1:cea%Ng) / cea%Mw(1:cea%Ng)
    end where

    if (sum(En(1:cea%Ng)) <= 0) then
       write(stderr, *) '[ERROR] subroutine calc_frozen_properties: sum of gaseous mass fractions must be positive.'
       error stop
    end if

    call TRANIN_core(cea, cea%Nfz, T, Nm, Nms, Nr, Ind, inds, Cprr, Con, Wmol, Xs, xss, wmols, Stc, Eta, En, &
         use_input_composition = .true.)

#ifndef NDEBUG
    if (Nm /= cea%Nms) then
       write(stderr, *) '[WARNING] subroutine calc_frozen_properties: Nm /= cea%Nms: ', Nm, cea%Nms

    else
       if (any(Ind(1:Nm) /= cea%inds(1:Nm))) then
          write(stderr, *) '[WARNING] subroutine calc_frozen_properties: Ind /= cea%inds.'
       end if

       if (any(abs(Xs(1:Nm) - cea%xss(1:Nm)) > 1d-12)) then
          write(stderr, *) '[WARNING] subroutine calc_frozen_properties: Xs /= cea%xss.'
       end if
    end if
#endif

    call calc_frozen_transport_mixture(Nm, Xs, Wmol, Cprr, Con, Eta, cpr_tmp, vis_tmp, confro_tmp, wtmol)

    cp_tmp = R0 * cpr_tmp * 1d-3  ! [kJ/(kg·K)]
    gamma_tmp = cp_tmp / (cp_tmp - R0 * 1d-3 / wtmol)

    mu_tmp = vis_tmp / 10  ! [µPa·s]
    k_tmp = confro_tmp * 1d-4  ! [W/(m·K)]
    Pr_tmp = 1d-3 * mu_tmp * cp_tmp / k_tmp

    if (present(cp)) cp = cp_tmp
    if (present(gamma)) gamma = gamma_tmp
    if (present(mu)) mu = mu_tmp
    if (present(k)) k = k_tmp
    if (present(Pr)) Pr = Pr_tmp

    return
  end subroutine calc_frozen_properties

end module mod_ext
