!----------------------------------------------------------!
!                       LABSWE.f90
! This module written in FORTRAN 90 implements the lattice
! Boltzmann method for shallow water equations (LABSWE),
! based on the 9-speed square lattices. It is adapted from
! the sample code presented in appendix B of
! Zhou, J. G. (2004). Lattice Boltzmann methods for shallow
! water flows. Springer.
! https://doi.org/10.1007/978-3-662-08276-8
! Contrary to the sample code, the time step and lattice
! spacing do not have to be taken as units. Also the
! module provides periodic boundary conditions,
! inflow-outflow boundary conditions in the x direction
! boundaries and no-slip boundary conditions in y direction
! boundaries.
! S. Fiset, Montreal, 2025
! ----------------------------------------------------------!
!                   List of Major Variables
! a, x, y, b, i, j, k - Loop integers
! domainX, domainY - Domain's size in x and y directions [m]
! dt - time step [s]
! dx, dy - lattice spacing in x and y directions [m]
! e - lattice velocity [m/s]
! ex, ey - x and y components of particles' velocities
! f  - Distribution function [m]
! feq  - local equilibrium distribution function [m]
! force_x - x-direction component of force term [m^2/s^2]
! force_y - y-direction component of force term [m^2/s^2]
! ftemp - Temple distribution function [m^2/s^2]
! gacl - Gravitational acceleration [m/s^2]
! h - depth [m]
! hOut - fixed depth at outflow [m]
! H_part - partial depth [m]
! Lx, Ly - Total lattice numbers in x and y directions [-]
! nu - Molecular viscosity  [m^2/s]
! q_in - Inflow discharge [m^2/s]
! tau - Relaxation time [-]
! time - Amount of time elapsed since start of simulation [s]
! u, v - x and y components of flow velocity [m/s]
! uOut - fixed velocity at outflow [m/s]
! zb - bed geometry
module Mu_LaB_SWE

    implicit none

    integer:: Lx,Ly,x,y,a,current_iteration, b,i,j,k,xf,yf,xb,yb,ix,iy,ixm1,ixp1
    integer, dimension(2):: hIndex
    logical:: stopSim, tauOk, velOk, celOk, FrOk
    character:: BCInflow, BCOutflow
    character(len=1) :: filename_separator
    character(len=50) :: project_name
    double precision:: ho,q_in,dx,dy,domainX,domainY,time,dt,eMin,e,tau,nu,hOut,&!,uOut & !necessary?
    & dt_6e2,one_8th_e4,one_3rd_e2,one_6th_e2,one_12th_e2, one_24th_e2,five_6th_g_e2,two_3rd_e2,eadotea,&
    & gacl = 9.81,hMax, uMax2, FrMax, Fr, Ma, consCriter,pi,epsilon,epsilon_base,nb, position_x, position_y, &
    & h_max, u_max, S, alpha_MMS, alpha_bath
    double precision, dimension(9):: ex,ey, eMax
    ! double precision, allocatable, dimension(:):: hIn,uIn ! not necessary?
    double precision, allocatable, dimension(:,:):: u,v,h,hLast,uLast,vLAst,hLast2,uLast2,vLast2,&
    & H_part,zb,consInLft,consInRgt,consOutLft,consOutRgt,hAnal,uAnal,vAnal,&
    & force_x_MMS,force_y_MMS!&
    ! &,C,Cz,Cb,tau_bx,tau_by,& !debug
    double precision, allocatable, dimension(:,:,:):: f,feq,ftemp,force_x,force_y

    ! Temporary debugging parameters
    integer :: parameter_mode, profile_mode

    double precision :: nu_input
    double precision :: alpha_hydro
    double precision :: h_test, u_test, v_test
    double precision :: wave_amplitude
    double precision, allocatable :: f_initial(:,:,:)
    double precision :: max_pop_error, pop_scale, pop_tol
    double precision :: max_h_error, max_u_error, max_v_error, max_eta_error

    ! ----------------------------------------------------------
    ! Stability diagnostics
    ! ----------------------------------------------------------
    integer :: stabilityUnit, historyUnit
    integer, parameter :: max_cells_reported = 10   ! cells listed per failed check
    logical :: logs_open = .false.
    logical :: halt_on_violation = .true.
    double precision :: mass_initial
    double precision :: src_mass_max                ! max_node |sum_a S_alpha| [m/step]
    integer          :: src_loc(2)

contains

function unix() result(is_unix)
    ! test if the operating system is Unix
    logical :: is_unix
    character (len=100) :: path
    call get_environment_variable("PATH",path)
    is_unix = path(1:1) == "/"
end function unix

subroutine setup
    character(len=100) :: cmd, fpath
    integer :: ierr

    ! create directory for eventual results
    call ensure_directory("data", len_trim("data"))
    project_name = trim(append_timestamp(project_name, len_trim(project_name)))
    fpath = 'data'//filename_separator//trim(project_name)
    cmd = 'mkdir '//trim(fpath)
    call EXECUTE_COMMAND_LINE(cmd, exitstat=ierr)
!    ierr = system(cmd)
    if (ierr /= 0) then
        print *, 'Error: Could not create the directory.'
        stop
    else
        print *, 'Directory "',trim(fpath), '" created successfully.'
    end if

    ! D2Q9 directions:
    ! 1 = E, 2 = NE, 3 = N, 4 = NW, 5 = W, 6 = SW, 7 = S, 8 = SE, 9 = Still

    ex = (/ 1.0d0,  1.0d0,  0.0d0, -1.0d0, -1.0d0, -1.0d0,  0.0d0,  1.0d0, 0.0d0 /)
    ey = (/ 0.0d0,  1.0d0,  1.0d0,  1.0d0,  0.0d0, -1.0d0, -1.0d0, -1.0d0, 0.0d0 /)

    ex(9) = 0.0d0; ey(9) = 0.0d0
    ex(:) = e*ex(:); ey(:) = e*ey(:) !scale for non unit lattice velocity

    ! constants to limit random error
    one_24th_e2=1.0d0/(24.0d0*e*e)
    one_12th_e2=2.0d0*one_24th_e2
    one_6th_e2 =2.0d0*one_12th_e2
    one_3rd_e2 =2.0d0*one_6th_e2
    one_8th_e4 = 1.0d0/(8.0d0*e*e*e*e)
    five_6th_g_e2 = 5.0d0*gacl*one_6th_e2
    two_3rd_e2 = 2.0d0*one_3rd_e2

    dt_6e2=dt/(6.0d0*e*e)

    ! ensure convergence does not occur in first 2 timesteps by initialising to -infinity
    hLast  = -huge(1.0d0); uLast  = -huge(1.0d0); vLast  = -huge(1.0d0)
    hLast2 = -huge(1.0d0); uLast2 = -huge(1.0d0); vLast2 = -huge(1.0d0)

    ! determine initial inlet depth and velocity
    ! h(1,:) = 1.0d-3 ! m, initial depth at inlet
    ! h(1,:) = 2.0d0 ! m, initial depth at inlet
    ! u(1,:) = q_in/h(1,:) ! m/s, initial velocity at inlet

    ! initialize the depth over the entire domain
    ! do x = 1, Lx
    !     h(x,:) = ho - zb(2*x,Ly/2) ! different array dimension
    ! end do

    ! commented do loop and moved compute_feq out of it for MMS

    ! compute the equilibrium distribution function feq
    call compute_feq

    ! initDepth: do
    !     ! compute the equilibrium distribution function feq
    !     call compute_feq

    !     ftemp = feq ! initialize the temporary distribution function

    !     if ( .NOT. check_consistency("east",h,u,e,consCriter,Ly,.FALSE.) ) then
    !         h = h + 1.0d-3 ! m, increase the depth at inlet by 1 mm
    !         ! commented because MMS requires new velocity inlet condition
    !         ! u(1,:) = q_in/(h(1,:)*DBLE(domainY)) ! m/s, update the velocity at inlet
    !     else
    !         print*, "Inlet consistency satisfied."
    !         exit initDepth ! exit loop if consistency is satisfied
    !     end if
    !     print*, "Initial depth at inlet:", h(1,Ly/2)
    ! end do initDepth

    stopSim = .false. ! reset stopSim flag before starting the simulation

    ! Set the initial distribution function to feq
    f = feq
    return
end subroutine setup

subroutine update_body_force

    double precision :: h_bar, eta_a
    integer          :: dx_a, dy_a, xn, yn

    do y = 1, Ly
        yf = y + 1; yb = y - 1
        if (yf > Ly) yf = yf - Ly
        if (yb < 1)  yb = Ly + yb

        do x = 1, Lx
            xf = x + 1; xb = x - 1
            if (xf > Lx) xf = xf - Lx
            if (xb < 1)  xb = Lx + xb

            do a = 1, 9

                ! Integer direction offsets from lattice velocity
                dx_a = nint(ex(a)/e)   ! -1, 0 or +1
                dy_a = nint(ey(a)/e)   ! -1, 0 or +1

                ! Neighbour node with periodic wrapping
                xn = x + dx_a
                if (xn > Lx) xn = xn - Lx
                if (xn < 1)  xn = xn + Lx

                yn = y + dy_a
                if (yn > Ly) yn = yn - Ly
                if (yn < 1)  yn = yn + Ly

                if (a == 9) then
                    ! Rest direction: no streaming, no hydrostatic force
                    force_x(9,x,y) = alpha_MMS * force_x_MMS(2*x, 2*y)
                    force_y(9,x,y) = alpha_MMS * force_y_MMS(2*x, 2*y)
                else
                    h_bar = 0.5d0*(h(x,y) + h(xn,yn))
                    eta_a = (h(xn,yn) + zb(2*xn, 2*yn)) &
                          - (h(x, y) + zb(2*x,  2*y ))

                    ! x-force: non-zero only for directions with x-component
                    force_x(a,x,y) = alpha_hydro * (-gacl * h_bar * eta_a &
                                   * DBLE(dx_a) / dx) &
                                   + alpha_MMS * force_x_MMS(2*x + dx_a, 2*y + dy_a)

                    ! y-force: non-zero only for directions with y-component
                    force_y(a,x,y) = alpha_hydro * (-gacl * h_bar * eta_a &
                                   * DBLE(dy_a) / dx) &
                                   + alpha_MMS * force_y_MMS(2*x + dx_a, 2*y + dy_a)
                end if

            end do
        end do
    end do

end subroutine update_body_force

subroutine collide_stream
    double precision :: gzs_pre, eadotU, S_alpha
    integer          :: ix_c, ix_f, ix_b, iy_c, iy_f, iy_b

    gzs_pre = 1.0d0 - 1.0d0/(2.0d0*tau)

    do y = 1, Ly
        yf = y + 1; yb = y - 1
        if (yf > Ly) yf = yf - Ly
        if (yb < 1)  yb = Ly + yb

        do x = 1, Lx
            xf = x + 1; xb = x - 1
            if (xf > Lx) xf = xf - Lx
            if (xb < 1)  xb = Lx + xb

            ix_c = 2*x;   ix_f = 2*x + 1; ix_b = 2*x - 1
            iy_c = 2*y;   iy_f = 2*y + 1; iy_b = 2*y - 1
            if (ix_f > 2*Lx+1) ix_f = ix_f - 2*Lx
            if (ix_b < 1)      ix_b = ix_b + 2*Lx
            if (iy_f > 2*Ly+1) iy_f = iy_f - 2*Ly
            if (iy_b < 1)      iy_b = iy_b + 2*Ly

                        ! Direction 1 (E)
            eadotea = ex(1)*ex(1) + ey(1)*ey(1)
            eadotU  = ex(1)*u(x,y) + ey(1)*v(x,y)
            S_alpha = gzs_pre * one_3rd_e2 * dt * ( &
                & (ex(1)-u(x,y))*force_x(1,x,y) + (ey(1)-v(x,y))*force_y(1,x,y) &
                & + 3.0d0*eadotU*(ex(1)*force_x(1,x,y)+ey(1)*force_y(1,x,y))/eadotea )
            ftemp(1,xf,y) = f(1,x,y) - (f(1,x,y)-feq(1,x,y))/tau + S_alpha

            ! Direction 2 (NE)
            eadotea = ex(2)*ex(2) + ey(2)*ey(2)
            eadotU  = ex(2)*u(x,y) + ey(2)*v(x,y)
            S_alpha = gzs_pre * one_12th_e2 * dt * ( &
                & (ex(2)-u(x,y))*force_x(2,x,y) + (ey(2)-v(x,y))*force_y(2,x,y) &
                & + 3.0d0*eadotU*(ex(2)*force_x(2,x,y)+ey(2)*force_y(2,x,y))/eadotea )
            ftemp(2,xf,yf) = f(2,x,y) - (f(2,x,y)-feq(2,x,y))/tau + S_alpha

            ! Direction 3 (N)
            eadotea = ex(3)*ex(3) + ey(3)*ey(3)
            eadotU  = ex(3)*u(x,y) + ey(3)*v(x,y)
            S_alpha = gzs_pre * one_3rd_e2 * dt * ( &
                & (ex(3)-u(x,y))*force_x(3,x,y) + (ey(3)-v(x,y))*force_y(3,x,y) &
                & + 3.0d0*eadotU*(ex(3)*force_x(3,x,y)+ey(3)*force_y(3,x,y))/eadotea )
            ftemp(3,x,yf) = f(3,x,y) - (f(3,x,y)-feq(3,x,y))/tau + S_alpha

            ! Direction 4 (NW)
            eadotea = ex(4)*ex(4) + ey(4)*ey(4)
            eadotU  = ex(4)*u(x,y) + ey(4)*v(x,y)
            S_alpha = gzs_pre * one_12th_e2 * dt * ( &
                & (ex(4)-u(x,y))*force_x(4,x,y) + (ey(4)-v(x,y))*force_y(4,x,y) &
                & + 3.0d0*eadotU*(ex(4)*force_x(4,x,y)+ey(4)*force_y(4,x,y))/eadotea )
            ftemp(4,xb,yf) = f(4,x,y) - (f(4,x,y)-feq(4,x,y))/tau + S_alpha

            ! Direction 5 (W)
            eadotea = ex(5)*ex(5) + ey(5)*ey(5)
            eadotU  = ex(5)*u(x,y) + ey(5)*v(x,y)
            S_alpha = gzs_pre * one_3rd_e2 * dt * ( &
                & (ex(5)-u(x,y))*force_x(5,x,y) + (ey(5)-v(x,y))*force_y(5,x,y) &
                & + 3.0d0*eadotU*(ex(5)*force_x(5,x,y)+ey(5)*force_y(5,x,y))/eadotea )
            ftemp(5,xb,y) = f(5,x,y) - (f(5,x,y)-feq(5,x,y))/tau + S_alpha

            ! Direction 6 (SW)
            eadotea = ex(6)*ex(6) + ey(6)*ey(6)
            eadotU  = ex(6)*u(x,y) + ey(6)*v(x,y)
            S_alpha = gzs_pre * one_12th_e2 * dt * ( &
                & (ex(6)-u(x,y))*force_x(6,x,y) + (ey(6)-v(x,y))*force_y(6,x,y) &
                & + 3.0d0*eadotU*(ex(6)*force_x(6,x,y)+ey(6)*force_y(6,x,y))/eadotea )
            ftemp(6,xb,yb) = f(6,x,y) - (f(6,x,y)-feq(6,x,y))/tau + S_alpha

            ! Direction 7 (S)
            eadotea = ex(7)*ex(7) + ey(7)*ey(7)
            eadotU  = ex(7)*u(x,y) + ey(7)*v(x,y)
            S_alpha = gzs_pre * one_3rd_e2 * dt * ( &
                & (ex(7)-u(x,y))*force_x(7,x,y) + (ey(7)-v(x,y))*force_y(7,x,y) &
                & + 3.0d0*eadotU*(ex(7)*force_x(7,x,y)+ey(7)*force_y(7,x,y))/eadotea )
            ftemp(7,x,yb) = f(7,x,y) - (f(7,x,y)-feq(7,x,y))/tau + S_alpha

            ! Direction 8 (SE)
            eadotea = ex(8)*ex(8) + ey(8)*ey(8)
            eadotU  = ex(8)*u(x,y) + ey(8)*v(x,y)
            S_alpha = gzs_pre * one_12th_e2 * dt * ( &
                & (ex(8)-u(x,y))*force_x(8,x,y) + (ey(8)-v(x,y))*force_y(8,x,y) &
                & + 3.0d0*eadotU*(ex(8)*force_x(8,x,y)+ey(8)*force_y(8,x,y))/eadotea )
            ftemp(8,xf,yb) = f(8,x,y) - (f(8,x,y)-feq(8,x,y))/tau + S_alpha

            ! Direction 9 (rest): unchanged
            ftemp(9,x,y) = f(9,x,y) - (f(9,x,y)-feq(9,x,y))/tau

        end do
    end do
    return
end subroutine collide_stream

subroutine solution
    use ieee_arithmetic, only: ieee_is_finite

    ! shift history: t-1 becomes t-2, current becomes t-1
    hLast2 = hLast; uLast2 = uLast; vLast2 = vLast
    hLast  = h    ; uLast  = u    ; vLast  = v

    ! compute physical variables h, u and v

    ! Set the distribution function f
    f = ftemp

    ! compute the velocity and depth
    h = 0.0d0
    u = 0.0d0
    v = 0.0d0
    do a = 1, 9
        h(:,:) = h(:,:) + f(a,:,:)
        u(:,:) = u(:,:) + ex(a)*f(a,:,:)
        v(:,:) = v(:,:) +  ey(a)*f(a,:,:)
    end do


    ! Check water depth before dividing to obtain velocity
    if (.not. all(ieee_is_finite(h))) then
        print*, "ERROR: Non-finite water depth."
        stopSim = .true.
        return
    end if

    if (minval(h) <= 0.0d0) then
        print*, "ERROR: Non-positive water depth."
        print*, "Minimum depth =", minval(h)
        print*, "Iteration =", current_iteration
        stopSim = .true.
        return
    end if

    ! GZS half-force velocity correction
    do x = 1, Lx
        do y = 1, Ly
            u(x,y) = (u(x,y) + 0.5d0*dt*0.5d0*(force_x(1,x,y) + force_x(5,x,y)))/h(x,y)
            v(x,y) = (v(x,y) + 0.5d0*dt*0.5d0*(force_y(3,x,y) + force_y(7,x,y)))/h(x,y)
        end do
    end do

    return

end subroutine solution

subroutine compute_feq
    do a = 1, 8
        feq(a,:,:) = h(:,:)*one_12th_e2*(ex(a)*u(:,:) + ey(a)*v(:,:)) &
            & + h(:,:)*one_8th_e4*(ex(a)*u(:,:) + ey(a)*v(:,:))**2    &
            & - h(:,:)*one_24th_e2*(u(:,:)*u(:,:) + v(:,:)*v(:,:))
        if (mod(a,2) /= 0) feq(a,:,:) = 4.0d0*feq(a,:,:)
    end do
    feq(9,:,:) = h(:,:)*(1.0d0 - two_3rd_e2*(u(:,:)*u(:,:) + v(:,:)*v(:,:)))
    return
end subroutine compute_feq

subroutine Noslip_BC

    ! this is for noslip boundary with Bounce back scheme

    ! for lower boundary
    do a = 2, 4
        ftemp(a,:,1) = ftemp(a+4,:,1)
    end do

    ! for upper boundary
    do a = 6, 8
        ftemp(a,:,Ly) = ftemp(a-4,:,Ly)
    end do

    ! for cylinder boundary
    ! do x = 1, Lx !debug
    !     do y = 1, Ly !debug
    !         if (C(x,y) == 0.5) then ! boundary node !debug
    !             xf = x + 1
    !             xb = x - 1
    !             yf = y + 1
    !             yb = y - 1

    !             ! apply bounce back scheme
    !             if (C(xf,y)  == 1) ftemp(5,x,y) = ftemp(1,x,y) ! E
    !             if (C(xf,yf) == 1) ftemp(6,x,y) = ftemp(2,x,y) ! NE
    !             if (C(x,yf)  == 1) ftemp(7,x,y) = ftemp(3,x,y) ! N
    !             if (C(xb,yf) == 1) ftemp(8,x,y) = ftemp(4,x,y) ! NW
    !             if (C(xb,y)  == 1) ftemp(1,x,y) = ftemp(5,x,y) ! W
    !             if (C(xb,yb) == 1) ftemp(2,x,y) = ftemp(6,x,y) ! SW
    !             if (C(x,yb)  == 1) ftemp(3,x,y) = ftemp(7,x,y) ! S
    !             if (C(xf,yb) == 1) ftemp(4,x,y) = ftemp(8,x,y) ! SE
    !         end if
    !     end do
    ! end do

    return
end subroutine Noslip_BC

subroutine Slip_BC

    ! this is for slip boundary with Bounce back scheme

    ! for lower boundary
    ftemp(2,:,1) = ftemp(8,:,1)
    ftemp(3,:,1) = ftemp(7,:,1)
    ftemp(4,:,1) = ftemp(6,:,1)

    ! for upper boundary
    ftemp(8,:,Ly) = ftemp(2,:,Ly)
    ftemp(7,:,Ly) = ftemp(3,:,Ly)
    ftemp(6,:,Ly) = ftemp(4,:,Ly)

    return
end subroutine Slip_BC

subroutine Inflow_Outflow_BC
    ! macroscopic values
    ! h(1,:) = h(2,:)
    ! h(Lx,:) = hOut ! m, fixed depth at outflow
    h(1,:) = hAnal(1,:)
    ! u(1,:) = q_in/(h(1,:)*DBLE(domainY)) ! m/s, inflow velocity
    ! u(1,:) = uAnal(1,:)
    ! u(Lx,:) = uAnal(Lx,:)
    ! u(1,:) = q_in/h(1,:)
    ! u(Lx,:) = q_in/h(Lx,:)
    v(1,:) = vAnal(1,:)
    v(Lx,:) = vAnal(Lx,:)
    u(1,:) = e - e/h(1,:)*(ftemp(3,1,:)+ftemp(7,1,:)+ftemp(9,1,:)+2.0d0*(ftemp(4,1,:)+ftemp(5,1,:)+ftemp(6,1,:)))
    ! uAnal = u_analytical(time, Lx, Ly)
    ! u(1,:) = uAnal(1,:)

    h(Lx,:) = hAnal(Lx,:) ! m, fixed depth at outflow
    ! h(Lx,:) = ftemp(3,Lx,:) + ftemp(7,Lx,:) + ftemp(9,Lx,:) + 2.0d0*(ftemp(1,Lx,:) + ftemp(2,Lx,:) + ftemp(8,Lx,:))/(1+u(Lx,:)/e)
    u(Lx,:) = -e + e/h(Lx,:)*(ftemp(3,Lx,:)+ftemp(7,Lx,:)+ftemp(9,Lx,:)&
        &+2.0d0*(ftemp(1,Lx,:)+ftemp(2,Lx,:)+ftemp(8,Lx,:))) ! consistency check equation

    if ( BCInflow == "i" ) then
        ! consInLft(1,:) = h(1,:)-ftemp(9,1,:) ! left side of the consistence equation
        ! do a = 3, 7
        !     consInLft(1,:) = consInLft(1,:) - ftemp(a,1,:)
        ! end do
        ! consInRgt(1,:) = h(1,:)*u(1,:)/e + ftemp(4,1,:) + ftemp(5,1,:) + ftemp(6,1,:) ! right side of the consistence equation
        ! do j = 1, Ly
        !     if ( abs(consInLft(1,j) - consInRgt(1,j)) > consCriter ) then
        !         print*, "consistency fails at node",1,j
        !         print*,consInLft(1,j),"/=", consInRgt(1,j)
        !         stopSim = .true.
        !     end if
        ! end do

        ! if ( .not. stopSim ) then

        ! consistence check
        ! if ( check_consistency("east",h,u,e,consCriter,Ly)) then
        if ( .TRUE. ) then !debug to omit consistency errors (continuity equation optional?)
            ! Following lines implement inflow BC (Zhou, p.59)
            ftemp(1,1,:) = ftemp(5,1,:) + 2.0d0*h(1,:)*u(1,:)/(3.0d0*e)
            ftemp(2,1,:) = h(1,:)*u(1,:)/(6.0d0*e) + ftemp(6,1,:) + 0.5d0*(ftemp(7,1,:) - ftemp(3,1,:))
            ftemp(8,1,:) = h(1,:)*u(1,:)/(6.0d0*e) + ftemp(4,1,:) + 0.5d0*(ftemp(3,1,:) - ftemp(7,1,:))
        end if
    elseif (BCInflow == "n") then
            ! Neumann BC at the inflow (p. 58)
            ftemp(1,1,:) = ftemp(1,2,:) ! neigbouring population
            ftemp(2,1,:) = ftemp(2,2,:) ! neigbouring population
            ftemp(8,1,:) = ftemp(8,2,:) ! neigbouring population
    else
        print*, "`BCInflow` variable incorrectly defined as:", BCInflow
        print*, "***Hint: the condition must be written all in lower case.***"
    end if

    if ( BCOutflow == "o" ) then
        ! consistence check
        consOutLft(1,:) = h(Lx,:)
        do a = 1, 9
            if (a >= 4 .and. a <=6 ) cycle
            consOutLft(1,:) = consOutLft(1,:) - ftemp(a,Lx,:)
        end do
        consOutRgt(1,:) = -h(Lx,:)*u(Lx,:)/e + ftemp(1,Lx,:) + ftemp(2,Lx,:) + ftemp(8,Lx,:)
        do j = 1, Ly
            if ( abs(consOutLft(1,j) - consOutRgt(1,j)) > consCriter ) then
                ! print*, "consistence fails at node",Lx,j ! commented because not important if continuous for MMS (debug)
                ! print*,consOutLft(1,j),"/=", consOutRgt(1,j) ! "" debug
                ! stopSim = .true. "" ! debug
            end if
        end do

        ! if ( .not. stopSim ) then
        if ( .TRUE. ) then ! debug
            ! Following lines implement outflow BC (Zhou, p.60)
            ftemp(5,Lx,:) = ftemp(1,Lx,:) - 2.0d0*h(Lx,:)*u(Lx,:)/(3.0d0*e)
            ftemp(4,Lx,:) = -h(Lx,:)*u(Lx,:)/(6.0d0*e) + ftemp(8,Lx,:) + 0.5d0*(ftemp(7,Lx,:) - ftemp(3,Lx,:))
            ftemp(6,Lx,:) = -h(Lx,:)*u(Lx,:)/(6.0d0*e) + ftemp(2,Lx,:) + 0.5d0*(ftemp(3,Lx,:) - ftemp(7,Lx,:))
        end if
    elseif (BCOutflow == "n") then
        ! Neumann BC at outflow (p. 58)
        ftemp(4,Lx,:) = ftemp(4,Lx-1,:) ! neigbouring population
        ftemp(5,Lx,:) = ftemp(5,Lx-1,:) ! neigbouring population
        ftemp(6,Lx,:) = ftemp(6,Lx-1,:) ! neigbouring population
    else
        print*, "`BCOutflow` variable incorrectly defined as:", BCOutflow
        print*, "***Hint: the condition must be written all in lower case.***"
    end if
end subroutine Inflow_Outflow_BC

subroutine ensure_directory(original_path, N_characters)
    implicit none

    character(1024), intent(in) :: original_path
    integer, intent(in) :: N_characters

    character(:), allocatable :: fixed_path
    logical :: exists!, ierr
    integer :: ierr
    character(len=100) :: cmd

    allocate(character(N_characters) :: fixed_path)

    fixed_path = original_path(1:N_characters) ! eliminates the erroneous characters added to the string when calling (caused by a bug?)

    inquire(file=trim(fixed_path), exist=exists)

    if (.not. exists) then
        cmd = 'mkdir '//trim(fixed_path)
        call EXECUTE_COMMAND_LINE(cmd, exitstat=ierr)
!        ierr = system(cmd)
        if (ierr /= 0) then
            print *, 'Error: Could not create the directory.'
            stop
        else
            print *, 'Directory "',trim(fixed_path), '" created successfully.'
        end if
    end if
end subroutine ensure_directory

subroutine write_csv
    implicit none
    integer :: io, try
    integer, parameter :: max_tries = 2
    character(len=100) :: fpath
    character(len=8)     :: date
    character(len=10)    :: t ! time
    character(len=5)     :: zone
    ! integer, dimension(8) :: d
    character(len=19) :: formatted_time
    ! call date_and_time (values=d)


    call date_and_time(DATE=date, TIME=t, ZONE=zone)
    formatted_time = date(1:4)//'-'//date(5:6)//'-'//date(7:8) &
               & //'T'//                             &
               & t(1:2)//'-'//t(3:4)//'-'//t(5:6)

!    fpath = './results/'//formatted_time//'.csv'
    write(fpath, "(A1,A1,A,A1,A,A1,A,A5,I8.8)"), '.', filename_separator, 'data', filename_separator, trim(project_name), filename_separator, trim(project_name), '.csv.', current_iteration
    write(6,*) ' Writing CSV results in file: '//fpath//" ... "

    try = 1
    do
        ! Try to open file explicitly for writing
        open(67, file=fpath, status='unknown', action='write', iostat=io)

        if (io == 0) exit  ! File opened successfully

        if (try >= max_tries) then
            print *, "ERROR: Cannot open file: ", trim(fpath)
            print *, "The file may be open in another program like Excel."
            stop
        end if

        print *, "WARNING: File is locked. Please close it (e.g. in Excel)."
        print *, "Retrying in 15 seconds..."
        call sleep_seconds(15)
        try = try + 1
    end do

    ! Write simulation parameters
    ! write(67, '(A)') 'Date,Iteration No.,tau,ujuj/e^2,gh/e^2,Fr'
    ! write(67, '(A,",",I10,",",F10.5,",",F10.5,",",F10.5,",",F10.5)') &
    !     trim(fdate()), current_iteration, tau, uMax2/(e*e), gacl*hMax/(e*e), FrMax

    ! Write CSV header
    write(67, '(A)') 'x (nodes),y (nodes),x (m),y (m),h + zb (m),zb (m),h (m),u (m/s),v (m/s), q (m^2/s)&
    &, h analytical (m), u analytical (m/s), h analytical + zb (m) ,&
    ! to add MMS source terms
    & Fx MMS, Fy MMS&
    &'

    ! Write data points
    do x = 1, Lx
        do y = 1, Ly
            write(67,'(2(I5,","),13(ES24.16,","))') &
                x, y, &
                dx*(DBLE(x)-0.5d0), dy*(DBLE(y)-0.5d0), &
                h(x,y) + zb(2*x,2*y), zb(2*x,2*y), h(x,y), &
                u(x,y), v(x,y), h(x,y)*u(x,y), hAnal(x,y), uAnal(x,y),  hAnal(x,y) + zb(2*x,2*y) ,&
                & force_x_MMS(2*x,2*y), force_y_MMS(2*x,2*y)
        end do
    end do
    close(67)
end subroutine write_csv

function append_timestamp(old_string, N_characters) result(string_w_timestamp)
    character(1024), intent(in) :: old_string
    integer, intent(in) :: N_characters
    character(1024) :: string_w_timestamp

    character(len=8)     :: date
    character(len=10)    :: t ! time
    character(len=5)     :: zone
    ! integer, dimension(8) :: d
    character(len=19) :: formatted_time
    character(:), allocatable :: allocated_string

    allocate(character(N_characters) :: allocated_string)

    allocated_string = trim(old_string(1:N_characters))

    ! call date_and_time (values=d)

    call date_and_time(DATE=date, TIME=t, ZONE=zone)
    formatted_time = date(1:4)//'-'//date(5:6)//'-'//date(7:8) &
               & //'T'//                             &
               & t(1:2)//'-'//t(3:4)//'-'//t(5:6)

    string_w_timestamp = trim(allocated_string)

    string_w_timestamp = trim(string_w_timestamp)//"-"//formatted_time

end function append_timestamp

subroutine sleep_seconds(n)
    integer, intent(in) :: n
    character(len=20) :: command
    write(command, '(A,I0,A)') 'timeout /T ', n, ' >nul'
    call system(command)
end subroutine sleep_seconds

subroutine end_simulation

    call close_stability_logs

    tauOk = .false.
    velOk = .false.
    celOk = .false.
    FrOk  = .false.

    hIndex = maxloc(h)
    hMax = h(hIndex(1),hIndex(2))
    uMax2 = 0
    FrMax = 0
    do x=1,Lx
        do y=1,Ly
            if (u(x,y)**2+v(x,y)**2>uMax2) uMax2 = u(x,y)**2+v(x,y)**2
            Fr = (u(x,y)**2 + v(x,y)**2)/h(x,y)
            if (Fr>FrMax) then
                FrMax=Fr
                i=x;j=y
            end if
        end do
    end do
    FrMax = dsqrt(FrMax/gacl)

    if (tau     > 0.5) tauOk = .true. ! stability condition 1
    if (uMax2   < e*e) velOk = .true. ! stability condition 2
    if (gacl*hMax<e*e) celOk = .true. ! stability condition 3
    if (FrMax   < 1)   FrOk  = .true. ! stability condition 4
    Ma = sqrt(uMax2)/(1.0d0/sqrt(3.0d0)*e)
    print*, "tau =",tau
    if (tauOk) then
        print*, "tau ok!"
    else
        print*, "tau NOT OKAY!!"
    end if
    print*, "u_ju_j/e^2 =", uMax2/(e*e)
    if (velOk) then
        print*, "velocity ok!"
    else
        print*, "velocity NOT OKAY!!"
    end if
    print*, "gh/e^2 =", gacl*hMax/(e*e)
    if (celOk) then
        print*, "celerity ok!"
    else
        print*, "celerity NOT OKAY!!"
    end if
    print*, "Fr max = ",FrMax, "at node:",i,j
    if (FrOk) then
        print*, "Froude ok!"
    else
        print*, "Froude NOT OKAY!!"
    end if
    print*, "Ma max = ",Ma!, "at node:",uIndex
    if (Ma<0.3) then
        print*, "Mach ok!"
    else
        print*, "Mach NOT OKAY!!"
    end if
end subroutine end_simulation

! double precision function h_in(currentTime)
!     implicit none
!     double precision, intent(in)    :: currentTime
!     h_in = H_part(1,Ly/2) + 4.0d0 - 4.0d0*dsin(pi*(4.0d0*currentTime/86.4d3 + 0.5d0))
! end function h_in

function centred_interpolation(originalArray, dimX, dimY) result(outputArray)
    implicit none
    integer,          intent(in) :: dimX, dimY
    double precision, intent(in) :: originalArray(:,:)
    double precision             :: outputArray(2*dimX+1, 2*dimY+1)
    integer                      :: ii, jj, im, ip, jm, jp

    do ii = 1, 2*dimX+1
        do jj = 1, 2*dimY+1
            ! Neighbouring node indices with periodic wrapping
            im = (ii-1)/2; if (im < 1)    im = dimX
            ip = (ii+1)/2; if (ip > dimX) ip = 1
            jm = (jj-1)/2; if (jm < 1)    jm = dimY
            jp = (jj+1)/2; if (jp > dimY) jp = 1

            if (mod(ii,2) == 0 .and. mod(jj,2) == 0) then
                outputArray(ii,jj) = originalArray(ii/2, jj/2)
            else if (mod(ii,2) == 0) then
                outputArray(ii,jj) = 0.5d0*(originalArray(ii/2,jm) + originalArray(ii/2,jp))
            else if (mod(jj,2) == 0) then
                outputArray(ii,jj) = 0.5d0*(originalArray(im,jj/2) + originalArray(ip,jj/2))
            else
                outputArray(ii,jj) = 0.25d0*(originalArray(im,jm) + originalArray(ip,jm) &
                    &                       + originalArray(im,jp) + originalArray(ip,jp))
            end if
        end do
    end do
end function centred_interpolation

! function h_analytical(currentTime, dimX, dimY) result(h_a)
!     implicit none
!     integer,          intent(in)    :: dimX, dimY
!     double precision, intent(in)    :: currentTime
!     double precision                :: h_a(dimX,dimY)
!     h_a = H_part + 4.0d0 - 4.0d0*dsin(pi*(4.0d0*currentTime/86.4d3+0.5d0))
! end function h_analytical

! function u_analytical(currentTime, dimX, dimY) result(u_a)
!     implicit none
!     integer,          intent(in)    :: dimX, dimY
!     double precision, intent(in)    :: currentTime
!     double precision                :: u_a(dimX,dimY)

!     hAnal = h_analytical(currentTime, Lx, Ly)
!     do i = 1, Lx
!         u_a(i,:) = (i*dx - 14.0d3)*pi/(5.4d3*hAnal(i,:))*dcos(pi*(4.0d0*time/86.4d3 + 0.5d0))
!     end do
! end function u_analytical

logical function check_consistency(direction, hCheck, uCheck, eCheck, criterionCheck, dim, printErrors)
    implicit none
    character(len=*), intent(in) :: direction ! north, south, east, west
    double precision, intent(in) :: hCheck(:,:), uCheck(:,:)
    double precision, intent(in) :: eCheck, criterionCheck
    integer, intent(in)          :: dim
    logical, optional, intent(in):: printErrors
    logical                      :: localPrintErrors
    double precision             :: consLft(dim), consRgt(dim)

    ! If printErrors not specified, default to TRUE
    if (MOD(current_iteration,100) == 0) then
        if (present(printErrors)) then ! print errors every 100 iterations if specified
            localPrintErrors = printErrors
        else
            localPrintErrors = .true.
        end if
    else
        localPrintErrors = .false.
    end if
    check_consistency = .false. ! Initialize to false

    if (direction == "east") then
        ! consistence check
        consLft(:) = hCheck(1,:)-ftemp(9,1,:) ! left side of the consistence equation
        do a = 3, 7
            consLft(:) = consLft(:) - ftemp(a,1,:)
        end do
        consRgt(:) = hCheck(1,:)*uCheck(1,:)/eCheck &
        & + ftemp(4,1,:) + ftemp(5,1,:) + ftemp(6,1,:) ! right side of the consistence equation

        do i = 1, dim
            if ( abs(consLft(i) - consRgt(i)) > criterionCheck ) then
                stopSim = .true.
                ! stopSim = .false. ! debug
                ! if (localPrintErrors) then
                print*, "Inlet consistency check failed at node", i
                print*, consLft(i), "=/=", consRgt(i)
                ! end if
            end if
        end do
    end if

    if (.NOT. stopSim) then
        check_consistency = .true. ! If no inconsistency found, return true
        ! print*, "Left side:", consLft(dim/2), "Right side:", consRgt(dim/2) !debug
    else

    end if

end function check_consistency

logical function check_convergence(phiCheck, phiLast, phiLast2, epsilonCheck)
    implicit none
    real(8), intent(in)  :: phiCheck(:,:), phiLast(:,:), phiLast2(:,:)
    real(8), intent(in)  :: epsilonCheck
    double precision     :: R

    ! R = || avg(phi^t, phi^(t-1)) - avg(phi^(t-1), phi^(t-2)) ||_2
    R = sqrt(sum((0.5d0*(phiCheck + phiLast) - 0.5d0*(phiLast + phiLast2))**2))

    if (R < epsilonCheck) then
        print*, "Solution converges."
        check_convergence = .true.
    else
        check_convergence = .false.
    end if

end function check_convergence

subroutine MMS_analytic_solution
    ! double precision:: phi
    double precision, dimension(3):: phi_0,phi_k,phi_x,phi_y,phi_xy,a_phix,a_phiy,a_phixy,BC_coeff ! MMS constants
    double precision, allocatable, dimension(:,:,:) :: phi,phi_1

    allocate (phi(3,Lx,Ly), phi_1(3,Lx,Ly))

    ! indices: 1-depth (h); 2-horizontal velocity (u); 3-vertical velocity (v)
    phi_0   = [2.0d0, 0.0d0, 0.0d0]
    phi_k   = [0.0d0, 0.0d0, 0.0d0]
    phi_x   = [0.0d0, 0.0d0, 0.0d0]
    phi_y   = [0.0d0, 0.0d0, 0.0d0]
    phi_xy  = [0.0d0, 0.0d0, 0.0d0]
    a_phix  = [0.75d0, 5.0d0/3.0d0, 1.5d0]
    a_phiy  = [1.0d0, 1.2d0, 1.0d0]
    a_phixy = [1.25d0, 0.2d0, 0.9d0]


    do i = 1, Lx
	position_x = DBLE(i - 0.5d0) * dx
        do j = 1, Ly
            position_y = DBLE(j - 0.5d0) * dy

            ! phi_1(:,i,j) = phi_k(:) &
            ! & + phi_x(:)  * DSIN(a_phix(:)  * pi * position_x / domainX) &
            ! & + phi_y(:)  * DSIN(a_phiy(:)  * pi * position_y / domainY) &
            ! & + phi_xy(:) * DSIN(a_phixy(:) * pi * position_x * position_y / (domainX * domainY))

            ! BC_coeff(1) = (position_x - 0.0d0)*(position_x - 0.0d0) * (domainX - position_x) ! depth
            ! ! BC_coeff(2) = (position_y - 0.0d0) * (domainY - position_y) ! u-velocity
            ! BC_coeff(2) = 1 ! u-velocity
            ! BC_coeff(3) = 1 ! v-velocity

            ! phi(:,i,j) = phi_0(:) + phi_1(:,i,j) * BC_coeff(:)

            ! if (phi(1,i,j) >= 0) then
            !     hAnal(i,j) = phi(1,i,j)
            ! else
            !     print *, "Error: Analytic solution has negative depth in i =", i, " j =", j
            !     return
            ! end if
            ! uAnal(i,j) = phi(2,i,j)
            ! vAnal(i,j) = phi(3,i,j)

            ! directly from Sympy code
            hAnal(i,j) = (2.0d0/3.0d0)*dsin(2.0d0*pi*position_x/domainX)+ 2.0d0
            uAnal(i,j) = 2.0d0/((2.0d0/3.0d0)*dsin(2.0d0*pi*position_x/domainX) + 2.0d0)
            vAnal(i,j) = 0.0d0

            if (hAnal(i,j) < 0) then
                print *, "Error: Analytic solution has negative depth in i =", i, " j =", j
                stopSim = .TRUE.
                exit
            end if
        end do
    end do
end subroutine MMS_analytic_solution

subroutine open_stability_logs
    ! Call once, after setup (needs project_name with timestamp, ex/ey scaled, h set).
    character(len=200) :: fdir

    fdir = 'data'//filename_separator//trim(project_name)//filename_separator

    open(newunit=stabilityUnit, file=trim(fdir)//'stability_log.txt', &
        & status='replace', action='write')
    open(newunit=historyUnit, file=trim(fdir)//'stability_history.csv', &
        & status='replace', action='write')
    logs_open = .true.

    write(stabilityUnit,'(A)') 'LBM STABILITY DIAGNOSTICS'
    write(stabilityUnit,'(A)') '========================================'
    write(stabilityUnit,'(A,ES16.8)') 'dx           = ', dx
    write(stabilityUnit,'(A,ES16.8)') 'dt           = ', dt
    write(stabilityUnit,'(A,ES16.8)') 'e            = ', e
    write(stabilityUnit,'(A,ES16.8)') 'tau          = ', tau
    write(stabilityUnit,'(A,ES16.8)') 'nu           = ', nu
    write(stabilityUnit,'(A,ES16.8)') 'S            = ', S
    write(stabilityUnit,'(A,I0)')     'profile_mode = ', profile_mode
    write(stabilityUnit,'(A,3ES12.4)') 'alpha hydro/MMS/bath = ', &
        & alpha_hydro, alpha_MMS, alpha_bath
    write(stabilityUnit,'(A,L1)')     'halt_on_violation = ', halt_on_violation
    write(stabilityUnit,'(A)') '========================================'
    flush(stabilityUnit)

    write(historyUnit,'(A)') 'iter,time,mass_drift,h_min,i_hmin,h_max,u_over_e_max,'// &
        & 'gh_over_e2_max,Fr_max,i_Frmax,f_min,feq_min,max_dh_neighbour,i_dh,'// &
        & 'src_mass_max,i_src'

    mass_initial = sum(h)
    src_mass_max = 0.0d0
    src_loc      = 0
end subroutine open_stability_logs


subroutine close_stability_logs
    if (.not. logs_open) return
    write(stabilityUnit,'(/,A)') '=============================================='
    write(stabilityUnit,'(A,I0)') 'FINAL ITERATION: ', current_iteration
    write(stabilityUnit,'(A,L1)') 'STOP SIMULATION FLAG: ', stopSim
    write(stabilityUnit,'(A)')    '=============================================='
    close(stabilityUnit)
    close(historyUnit)
    logs_open = .false.
end subroutine close_stability_logs


subroutine audit_fields(stage, hh, uu, vv, failed)
    ! Checks h > 0, finiteness, u^2/e^2 < 1, gh/e^2 < 1, Fr < 1 on any (h,u,v) field.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    character(len=*), intent(in)  :: stage
    double precision, intent(in)  :: hh(:,:), uu(:,:), vv(:,:)
    logical,          intent(out) :: failed

    integer          :: ii, jj, n_fail
    integer          :: locU(2), locC(2), locF(2), locH(2)
    double precision :: speed2, U2E2, C2E2, Fr2
    double precision :: U2E2_max, C2E2_max, Fr2_max, h_min

    failed   = .false.
    n_fail   = 0
    U2E2_max = 0.0d0; C2E2_max = 0.0d0; Fr2_max = 0.0d0
    h_min    = huge(1.0d0)
    locU = 0; locC = 0; locF = 0; locH = 0

    do jj = 1, Ly
        do ii = 1, Lx

            if (.not. (ieee_is_finite(hh(ii,jj)) .and. ieee_is_finite(uu(ii,jj)) &
                & .and. ieee_is_finite(vv(ii,jj)))) then
                call report(ii, jj, 'NON-FINITE h/u/v', 0.0d0)
                cycle
            end if

            if (hh(ii,jj) < h_min) then
                h_min = hh(ii,jj); locH = [ii, jj]
            end if

            if (hh(ii,jj) <= 0.0d0) then
                call report(ii, jj, 'NON-POSITIVE DEPTH', hh(ii,jj))
                cycle
            end if

            speed2 = uu(ii,jj)**2 + vv(ii,jj)**2
            U2E2   = speed2/(e*e)
            C2E2   = gacl*hh(ii,jj)/(e*e)
            Fr2    = speed2/(gacl*hh(ii,jj))

            if (U2E2 > U2E2_max) then
                U2E2_max = U2E2; locU = [ii, jj]
            end if
            if (C2E2 > C2E2_max) then
                C2E2_max = C2E2; locC = [ii, jj]
            end if
            if (Fr2 > Fr2_max) then
                Fr2_max = Fr2; locF = [ii, jj]
            end if

            if (U2E2 >= 1.0d0) call report(ii, jj, 'U^2/E^2 >= 1', U2E2)
            if (C2E2 >= 1.0d0) call report(ii, jj, 'GH/E^2 >= 1', C2E2)
            if (Fr2  >= 1.0d0) call report(ii, jj, 'FROUDE >= 1', sqrt(Fr2))

        end do
    end do

    if (failed) then
        write(stabilityUnit,'(A,I0,1X,A,A,I0,A)') 'ITER=', current_iteration, &
            & stage, ': ', n_fail, ' violation(s) in total'
        write(stabilityUnit,'(A,ES14.6,A,2(I0,1X))') '   h_min     =', h_min,          '  at ', locH
        write(stabilityUnit,'(A,ES14.6,A,2(I0,1X))') '   max u2/e2 =', U2E2_max,       '  at ', locU
        write(stabilityUnit,'(A,ES14.6,A,2(I0,1X))') '   max gh/e2 =', C2E2_max,       '  at ', locC
        write(stabilityUnit,'(A,ES14.6,A,2(I0,1X))') '   max Fr    =', sqrt(Fr2_max),  '  at ', locF
        flush(stabilityUnit)
    end if

contains

    subroutine report(ic, jc, what, val)
        integer,          intent(in) :: ic, jc
        character(len=*), intent(in) :: what
        double precision, intent(in) :: val
        failed = .true.
        n_fail = n_fail + 1
        if (n_fail <= max_cells_reported) then
            write(stabilityUnit,'(A,I0,1X,A,1X,A,I0,A,I0,A,1X,A,1X,ES16.8)') &
                & 'ITER=', current_iteration, stage, 'CELL=(', ic, ',', jc, ')', what, val
        end if
    end subroutine report

end subroutine audit_fields


subroutine validate_postcollision(failed)
    ! Reconstructs the candidate (h,u,v) from ftemp exactly as `solution` would,
    ! and audits it BEFORE it is accepted. On failure, dumps the mid-row profile.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    logical, intent(out) :: failed

    double precision, allocatable :: hC(:,:), uC(:,:), vC(:,:)
    integer :: ii, jj, ia

    allocate(hC(Lx,Ly), uC(Lx,Ly), vC(Lx,Ly))
    hC = 0.0d0; uC = 0.0d0; vC = 0.0d0

    do ia = 1, 9
        hC = hC + ftemp(ia,:,:)
        uC = uC + ex(ia)*ftemp(ia,:,:)
        vC = vC + ey(ia)*ftemp(ia,:,:)
    end do

    ! Same half-force correction as subroutine `solution` (keep these in sync!)
    do jj = 1, Ly
        do ii = 1, Lx
            if (ieee_is_finite(hC(ii,jj)) .and. hC(ii,jj) > 0.0d0) then
                uC(ii,jj) = (uC(ii,jj) + 0.5d0*dt*0.5d0*(force_x(1,ii,jj) + force_x(5,ii,jj)))/hC(ii,jj)
                vC(ii,jj) = (vC(ii,jj) + 0.5d0*dt*0.5d0*(force_y(3,ii,jj) + force_y(7,ii,jj)))/hC(ii,jj)
            end if
        end do
    end do

    call audit_fields('POST-COLLISION', hC, uC, vC, failed)

    if (failed) call dump_row_profile(hC, uC)

end subroutine validate_postcollision


subroutine dump_row_profile(hC, uC)
    ! Row Ly/2: last accepted state (h,u,f,feq), forces used this step, and the
    ! rejected candidate (hC,uC) side by side.
    double precision, intent(in) :: hC(:,:), uC(:,:)
    integer :: ii, jm, ia
    double precision :: s

    jm = max(1, Ly/2)
    write(stabilityUnit,'(/,A,I0,A)') 'ROW PROFILE (j = ', jm, ')'
    write(stabilityUnit,'(A4,12A14)') 'i', 'x', 'h_last', 'u_last', 'Fr_last', &
        & 'h-hAnal', 'Fx(1)', 'Fx(5)', 'sum_a S_a', 'min f', 'min feq', 'h_cand', 'u_cand'
    do ii = 1, Lx
        s = 0.0d0
        do ia = 1, 9
            s = s + gzs_source(ia, ii, jm)
        end do
        write(stabilityUnit,'(I4,12ES14.5)') ii, (DBLE(ii)-0.5d0)*dx, &
            & h(ii,jm), u(ii,jm), abs(u(ii,jm))/sqrt(gacl*h(ii,jm)), &
            & h(ii,jm) - hAnal(ii,jm), force_x(1,ii,jm), force_x(5,ii,jm), s, &
            & minval(f(:,ii,jm)), minval(feq(:,ii,jm)), hC(ii,jm), uC(ii,jm)
    end do
    flush(stabilityUnit)
end subroutine dump_row_profile


double precision function gzs_source(ia, ii, jj)
    ! Replicates S_alpha from collide_stream for direction ia at node (ii,jj).
    ! Direction 9 receives no source in collide_stream, so it returns 0 here.
    integer, intent(in) :: ia, ii, jj
    double precision :: w, ea2, eaU

    if (ia == 9) then
        gzs_source = 0.0d0
        return
    end if

    if (mod(ia,2) /= 0) then
        w = one_3rd_e2
    else
        w = one_12th_e2
    end if

    ea2 = ex(ia)*ex(ia) + ey(ia)*ey(ia)
    eaU = ex(ia)*u(ii,jj) + ey(ia)*v(ii,jj)

    gzs_source = (1.0d0 - 1.0d0/(2.0d0*tau)) * w * dt * ( &
        & (ex(ia)-u(ii,jj))*force_x(ia,ii,jj) + (ey(ia)-v(ii,jj))*force_y(ia,ii,jj) &
        & + 3.0d0*eaU*(ex(ia)*force_x(ia,ii,jj) + ey(ia)*force_y(ia,ii,jj))/ea2 )
end function gzs_source


subroutine measure_source_imbalance
    ! Call right after update_body_force (same u, v, force as collide_stream uses).
    ! A forcing scheme must not create mass: sum_a S_alpha should be ~1e-16.
    integer :: ii, jj, ia
    double precision :: s

    src_mass_max = 0.0d0
    src_loc      = 0
    do jj = 1, Ly
        do ii = 1, Lx
            s = 0.0d0
            do ia = 1, 9
                s = s + gzs_source(ia, ii, jj)
            end do
            if (abs(s) > src_mass_max) then
                src_mass_max = abs(s)
                src_loc      = [ii, jj]
            end if
        end do
    end do
end subroutine measure_source_imbalance


subroutine log_history
    ! One CSV row per call. Call after compute_feq so f, feq, h, u, v are consistent.
    integer          :: locH(2), locF(2), locS(2)
    double precision :: mass_drift, u_e_max, gh_e2_max, Fr_max, steep
    double precision, allocatable :: FrLoc(:,:), dh(:,:)

    if (.not. logs_open) return

    allocate(FrLoc(Lx,Ly), dh(Lx,Ly))
    FrLoc = sqrt((u*u + v*v)/(gacl*h))
    dh    = abs(cshift(h, 1, dim=1) - h)     ! neighbour jump in x (periodic)

    mass_drift = (sum(h) - mass_initial)/mass_initial
    u_e_max    = sqrt(maxval(u*u + v*v))/e
    gh_e2_max  = gacl*maxval(h)/(e*e)
    Fr_max     = maxval(FrLoc)
    steep      = maxval(dh)
    locH = minloc(h); locF = maxloc(FrLoc); locS = maxloc(dh)

    write(historyUnit, &
        & '(I0,3(",",ES16.8),",",I0,4(",",ES16.8),",",I0,3(",",ES16.8),",",I0,",",ES16.8,",",I0)') &
        & current_iteration, time, mass_drift, minval(h), locH(1), maxval(h), &
        & u_e_max, gh_e2_max, Fr_max, locF(1), minval(f), minval(feq), &
        & steep, locS(1), src_mass_max, src_loc(1)
end subroutine log_history

end module Mu_LaB_SWE


