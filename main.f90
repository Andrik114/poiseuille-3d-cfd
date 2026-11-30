!==============================================================================
!==============================================================================
!==============================================================================
!==============================================================================
    program Navier_Stokes
!==============================================================================
!==============================================================================
!==============================================================================
! Variable declarations

    implicit none

    !Integer variables
    integer :: imax,jmax,kmax,i_mid,j_mid,k_mid
    integer :: i,j,k,iter
    integer :: itermax

    !Real variables
    real(8) :: xlength,ylength,zlength
    real(8) :: dx,dy,dz,d2udx2,d2udy2,d2udz2,d2vdx2,d2vdy2,d2vdz2,d2wdx2,d2wdy2,d2wdz2
    real(8) :: du2dx,duvdy,duwdz,duvdx,dv2dy,dvwdz,duwdx,dvwdy,dw2dz
    real(8) :: y_pos,z_pos
    real(8) :: dt,t,tend
    real(8) :: Re,tau,umax,vmax,wmax,dt_visc,dt_u,dt_v,dt_w
    real(8) :: gx,gy,gz
    real(8) :: gamma
    real(8) :: omega
    real(8) :: eps
    real(8) :: residual

    !Three-dimensional array variables
    real(8), dimension(:,:,:), allocatable :: &
                u,v,w,p
    real(8), dimension(:,:,:), allocatable :: &
                F,G,H,rhs

!==============================================================================
!==============================================================================
! Define the grid

    imax=150
    jmax=40
    kmax=40

!==============================================================================
!==============================================================================
! Spatial domain definition

    xlength=6.0d0
    ylength=1.0d0
    zlength=1.0d0

!==============================================================================
!==============================================================================
! Problem parameters definition

    !Reynolds number
    Re=10.0d0

    !Gravity
    gx=0.0d0
    gy=0.0d0
    gz=0.0d0

    !Parameters for the F and G equations
    gamma=0.5d0

    !Parameters for the stability condition
    tau=0.5d0
    tend=100.0d0

    !Parameters for the pressure solver
    omega=1.82d0
    eps=0.001d0
    itermax=200000

!==============================================================================
!==============================================================================
! Meshing

    dx=xlength/real(imax)
    dy=ylength/real(jmax)
    dz=zlength/real(kmax)

!==============================================================================
!==============================================================================
! Allocation

    allocate(u(0:imax,0:jmax+1,0:kmax+1))
    allocate(v(0:imax+1,0:jmax,0:kmax+1))
    allocate(w(0:imax+1,0:jmax+1,0:kmax))
    allocate(p(0:imax+1,0:jmax+1,0:kmax+1))

    allocate(F(0:imax,0:jmax+1,0:kmax+1))
    allocate(G(0:imax+1,0:jmax,0:kmax+1))
    allocate(H(0:imax+1,0:jmax+1,0:kmax))

    allocate(rhs(1:imax,1:jmax,1:kmax))

!==============================================================================
!==============================================================================
! Initial conditions

    u=1.0d0
    v=0.0d0
    w=0.0d0
    p=0.0d0
    F=0.0d0
    G=0.0d0
    H=0.0d0
    rhs=0.0d0

    t=0.0d0

!==============================================================================
!==============================================================================
! Define the time-stepping loop

    do while (t<tend-1.0d-8)
    !==============================================================================
    !==============================================================================
    ! Apply the stability condition and calculate the time step (dt)
        
        umax = maxval(abs(u))
        vmax = maxval(abs(v))
        wmax = maxval(abs(w))

        dt_visc=(Re/2.0d0)*(dx*dx*dy*dy*dz*dz)/(dx*dx*dy*dy + dx*dx*dz*dz + dy*dy*dz*dz)

        if (umax>0.0) then
            dt_u=dx/umax
        else
            dt_u=huge(1.0)
        end if

        if (vmax>0.0) then
            dt_v=dy/vmax
        else
            dt_v=huge(1.0)
        end if

        if (wmax>0.0d0) then
            dt_w=dz/wmax
        else
            dt_w=huge(1.0d0)
        end if

        dt=tau*min(dt_visc,dt_u,dt_v,dt_w)

        if (t+dt>tend-1.0d-8) dt=tend-t

    !==============================================================================
    !==============================================================================
    ! Apply boundary conditions

        !Left boundary: Inflow
        u(0,1:jmax,1:kmax)=1.0d0
        v(0,1:jmax-1,1:kmax)=-v(1,1:jmax-1,1:kmax)
        w(0,1:jmax,1:kmax-1)=-w(1,1:jmax,1:kmax-1)

        !Right boundary: Outflow
        u(imax,1:jmax,1:kmax)=u(imax-1,1:jmax,1:kmax)
        v(imax+1,1:jmax-1,1:kmax)=v(imax,1:jmax-1,1:kmax)
        w(imax+1,1:jmax,1:kmax-1)=w(imax,1:jmax,1:kmax-1)

        !Bottom boundary: No-slip
        v(1:imax,0,1:kmax)=0.0d0
        u(0:imax,0,1:kmax)=-u(0:imax,1,1:kmax)
        w(1:imax,0,1:kmax-1)=-w(1:imax,1,1:kmax-1)

        !Top boundary: No-slip
        v(1:imax,jmax,1:kmax)=0.0d0
        u(0:imax,jmax+1,1:kmax)=-u(0:imax,jmax,1:kmax)
        w(1:imax,jmax+1,1:kmax-1)=-w(1:imax,jmax,1:kmax-1)

        !Back boundary: No-slip
        w(1:imax,1:jmax,0)=0.0d0
        u(0:imax,1:jmax,0)=-u(0:imax,1:jmax,1)
        v(1:imax,1:jmax-1,0)=-v(1:imax,1:jmax-1,1)

        !Front boundary: No-slip
        w(1:imax,1:jmax,kmax)= 0.0d0
        u(0:imax,1:jmax,kmax+1)=-u(0:imax,1:jmax,kmax)
        v(1:imax,1:jmax-1,kmax+1)=-v(1:imax,1:jmax-1,kmax)

    !==============================================================================
    !==============================================================================
    ! Compute F

        do k=1,kmax
            do j=1,jmax
                do i=1,imax-1

                    d2udx2=(u(i+1,j,k)-2.0d0*u(i,j,k)+u(i-1,j,k))/dx**2

                    d2udy2=(u(i,j+1,k)-2.0d0*u(i,j,k)+u(i,j-1,k))/dy**2

                    d2udz2=(u(i,j,k+1)-2.0d0*u(i,j,k)+u(i,j,k-1))/dz**2

                    du2dx=((u(i,j,k)+u(i+1,j,k))**2-(u(i-1,j,k)+u(i,j,k))**2)/(4.0d0*dx)+gamma/(4.0d0*dx)*&
                          (abs(u(i,j,k)+u(i+1,j,k))*(u(i,j,k)-u(i+1,j,k))-&
                          abs(u(i-1,j,k)+u(i,j,k))*(u(i-1,j,k)-u(i,j,k)))

                    duvdy=((v(i,j,k)+v(i+1,j,k))*(u(i,j,k)+u(i,j+1,k))-(v(i,j-1,k)+v(i+1,j-1,k))*(u(i,j-1,k)+u(i,j,k)))/(4.0d0*dy)+&
                          gamma/(4.0d0*dy)*(&
                          abs(v(i,j,k)+v(i+1,j,k))*(u(i,j,k)-u(i,j+1,k))-abs(v(i,j-1,k)+v(i+1,j-1,k))*(u(i,j-1,k)-u(i,j,k)))

                    duwdz=((w(i,j,k)+w(i+1,j,k))*(u(i,j,k)+u(i,j,k+1))-(w(i,j,k-1)+w(i+1,j,k-1))*(u(i,j,k-1)+u(i,j,k)))/(4.0d0*dz)+&
                          gamma/(4.0d0*dz)*(&
                          abs(w(i,j,k)+w(i+1,j,k))*(u(i,j,k)-u(i,j,k+1))-abs(w(i,j,k-1)+w(i+1,j,k-1))*(u(i,j,k-1)-u(i,j,k)))

                    F(i,j,k)=u(i,j,k) + dt*((1.0d0/Re)*(d2udx2+d2udy2+d2udz2) - du2dx - duvdy - duwdz + gx)

                end do
            end do
        end do

    !==============================================================================
    !==============================================================================
    ! Apply boundary values for F

        F(0,1:jmax,1:kmax)=u(0,1:jmax,1:kmax)
        F(imax,1:jmax,1:kmax)=u(imax,1:jmax,1:kmax)

    !==============================================================================
    !==============================================================================
    ! Compute G

        do k=1,kmax
            do j=1,jmax-1
                do i=1,imax

                    d2vdx2=(v(i+1,j,k)-2.0d0*v(i,j,k)+v(i-1,j,k))/dx**2

                    d2vdy2=(v(i,j+1,k)-2.0d0*v(i,j,k)+v(i,j-1,k))/dy**2

                    d2vdz2=(v(i,j,k+1)-2.0d0*v(i,j,k)+v(i,j,k-1))/dz**2

                    duvdx=((u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))-(u(i-1,j,k)+u(i-1,j+1,k))*(v(i-1,j,k)+v(i,j,k)))/(4.0d0*dx)+&
                          gamma/(4.0d0*dx)*(&
                          abs(u(i,j,k)+u(i,j+1,k))*(v(i,j,k)-v(i+1,j,k))-abs(u(i-1,j,k)+u(i-1,j+1,k))*(v(i-1,j,k)-v(i,j,k)))

                    dv2dy=((v(i,j,k)+v(i,j+1,k))**2-(v(i,j-1,k)+v(i,j,k))**2)/(4.0d0*dy)+gamma/(4.0d0*dy)*&
                          (abs(v(i,j,k)+v(i,j+1,k))*(v(i,j,k)-v(i,j+1,k))-&
                          abs(v(i,j-1,k)+v(i,j,k))*(v(i,j-1,k)-v(i,j,k)))

                    dvwdz=((w(i,j,k)+w(i,j+1,k))*(v(i,j,k)+v(i,j,k+1))-(w(i,j,k-1)+w(i,j+1,k-1))*(v(i,j,k-1)+v(i,j,k)))/(4.0d0*dz)+&
                          gamma/(4.0d0*dz)*(&
                          abs(w(i,j,k)+w(i,j+1,k))*(v(i,j,k)-v(i,j,k+1))-abs(w(i,j,k-1)+w(i,j+1,k-1))*(v(i,j,k-1)-v(i,j,k)))

                    G(i,j,k)=v(i,j,k) + dt*((1.0d0/Re)*(d2vdx2+d2vdy2+d2vdz2) - duvdx - dv2dy - dvwdz + gy)

                end do
            end do
        end do

    !==============================================================================
    !==============================================================================
    ! Apply boundary values for G

        G(1:imax,0,1:kmax)=v(1:imax,0,1:kmax)
        G(1:imax,jmax,1:kmax)=v(1:imax,jmax,1:kmax)

    !==============================================================================
    !==============================================================================
    ! Compute H

        do k=1,kmax-1
            do j=1,jmax
                do i=1,imax

                    d2wdx2=(w(i+1,j,k)-2.0d0*w(i,j,k)+w(i-1,j,k))/dx**2

                    d2wdy2=(w(i,j+1,k)-2.0d0*w(i,j,k)+w(i,j-1,k))/dy**2

                    d2wdz2=(w(i,j,k+1)-2.0d0*w(i,j,k)+w(i,j,k-1))/dz**2

                    duwdx=((u(i,j,k)+u(i,j,k+1))*(w(i,j,k)+w(i+1,j,k))-(u(i-1,j,k)+u(i-1,j,k+1))*(w(i-1,j,k)+w(i,j,k)))/(4.0d0*dx)+&
                          gamma/(4.0d0*dx)*(&
                          abs(u(i,j,k)+u(i,j,k+1))*(w(i,j,k)-w(i+1,j,k))-abs(u(i-1,j,k)+u(i-1,j,k+1))*(w(i-1,j,k)-w(i,j,k)))

                    dvwdy=((v(i,j,k)+v(i,j,k+1))*(w(i,j,k)+w(i,j+1,k))-(v(i,j-1,k)+v(i,j-1,k+1))*(w(i,j-1,k)+w(i,j,k)))/(4.0d0*dy)+&
                          gamma/(4.0d0*dy)*(&
                          abs(v(i,j,k)+v(i,j,k+1))*(w(i,j,k)-w(i,j+1,k))-abs(v(i,j-1,k)+v(i,j-1,k+1))*(w(i,j-1,k)-w(i,j,k)))

                    dw2dz=((w(i,j,k)+w(i,j,k+1))**2-(w(i,j,k-1)+w(i,j,k))**2)/(4.0d0*dz)+gamma/(4.0d0*dz)*&
                          (abs(w(i,j,k)+w(i,j,k+1))*(w(i,j,k)-w(i,j,k+1))-&
                          abs(w(i,j,k-1)+w(i,j,k))*(w(i,j,k-1)-w(i,j,k)))

                    H(i,j,k)=w(i,j,k) + dt*((1.0d0/Re)*(d2wdx2+d2wdy2+d2wdz2) - duwdx - dvwdy - dw2dz + gz)

                end do
            end do
        end do
    
    !==============================================================================
    !==============================================================================
    ! Apply boundary values for H

        H(1:imax,1:jmax,0)=w(1:imax,1:jmax,0)
        H(1:imax,1:jmax,kmax)=w(1:imax,1:jmax,kmax)

    !==============================================================================
    !==============================================================================
    ! Compute rhs

        do k=1,kmax
            do j=1,jmax
                do i=1,imax

                    rhs(i,j,k)=(1.0d0/dt)*( (F(i,j,k)-F(i-1,j,k))/dx + (G(i,j,k)-G(i,j-1,k))/dy + (H(i,j,k)-H(i,j,k-1))/dz )

                end do
            end do
        end do

    !==============================================================================
    !==============================================================================
    ! Solve the pressure Poisson equation using the SOR method

        iter = 0
        residual = 1.0d0

        do while ((residual>eps).and.(iter<itermax))
            !==============================================================================
            !==============================================================================
            ! Apply Neumann boundary conditions for pressure

                !Left boundary
                p(0,1:jmax,1:kmax)=p(1,1:jmax,1:kmax)

                !Right boundary
                p(imax+1,1:jmax,1:kmax)=p(imax,1:jmax,1:kmax)

                !Bottom boundary
                p(1:imax,0,1:kmax)=p(1:imax,1,1:kmax)

                !Top boundary
                p(1:imax,jmax+1,1:kmax)=p(1:imax,jmax,1:kmax)

                !Back boundary
                p(1:imax,1:jmax,0)=p(1:imax,1:jmax,1)

                !Front boundary
                p(1:imax,1:jmax,kmax+1)=p(1:imax,1:jmax,kmax)

            !==============================================================================
            !==============================================================================
            ! Perform the SOR iterations

                do k = 1, kmax
                    do j = 1, jmax
                        do i = 1, imax

                            p(i,j,k)=(1.0d0-omega)*p(i,j,k) + omega * ( &
                                     (p(i+1,j,k)+p(i-1,j,k))/dx**2 + &
                                     (p(i,j+1,k)+p(i,j-1,k))/dy**2 + &
                                     (p(i,j,k+1)+p(i,j,k-1))/dz**2 - &
                                     rhs(i,j,k) ) / ( &
                                     2.0d0/dx**2 + 2.0d0/dy**2 + 2.0d0/dz**2 )

                        end do
                    end do
                end do

            !==============================================================================
            !==============================================================================
            ! Reapply Neumann boundary conditions for pressure

                !Left boundary
                p(0,1:jmax,1:kmax)=p(1,1:jmax,1:kmax)

                !Right boundary
                p(imax+1,1:jmax,1:kmax)=p(imax,1:jmax,1:kmax)

                !Bottom boundary
                p(1:imax,0,1:kmax)=p(1:imax,1,1:kmax)

                !Top boundary
                p(1:imax,jmax+1,1:kmax)=p(1:imax,jmax,1:kmax)

                !Back boundary
                p(1:imax,1:jmax,0)=p(1:imax,1:jmax,1)

                !Front boundary
                p(1:imax,1:jmax,kmax+1)=p(1:imax,1:jmax,kmax)

            !==============================================================================
            !==============================================================================
            ! Compute the residual

                residual = 0.0d0

                do k = 1, kmax
                    do j = 1, jmax
                        do i = 1, imax

                            residual=residual + ( &
                                     (p(i+1,j,k)-2.0d0*p(i,j,k)+p(i-1,j,k))/dx**2 + &
                                     (p(i,j+1,k)-2.0d0*p(i,j,k)+p(i,j-1,k))/dy**2 + &
                                     (p(i,j,k+1)-2.0d0*p(i,j,k)+p(i,j,k-1))/dz**2 - &
                                     rhs(i,j,k) )**2

                        end do
                    end do
                end do

                residual=sqrt(residual/dble(imax*jmax*kmax))

                iter=iter + 1

        end do
    
        ! Check convergence
        if (residual>eps) then
            print *, "ERROR: El metodo SOR no convergio"
            print *, "t        =", t
            print *, "iter     =", iter
            print *, "residual =", residual
            stop
        end if


    !==============================================================================
    !==============================================================================
    ! Update u

        do k=1,kmax
            do j=1,jmax
                do i=1,imax-1

                    u(i,j,k) = F(i,j,k) - (dt/dx)*(p(i+1,j,k)-p(i,j,k))

                end do
            end do
        end do

    !==============================================================================
    !==============================================================================
    ! Update v

        do k=1,kmax
            do j=1,jmax-1
                do i=1,imax

                    v(i,j,k) = G(i,j,k) - (dt/dy)*(p(i,j+1,k)-p(i,j,k))

                end do
            end do
        end do

    !==============================================================================
    !==============================================================================
    ! Update w

        do k=1,kmax-1
            do j=1,jmax
                do i=1,imax

                    w(i,j,k) = H(i,j,k) - (dt/dz)*(p(i,j,k+1)-p(i,j,k))

                end do
            end do
        end do

    !==============================================================================
    !==============================================================================
    ! Advance time

        t = t + dt

        write(*,'(A,F8.4,A,I6,A,ES12.4)') &
            't = ', t, '   SOR = ', iter, '   residual = ', residual

    end do


!==============================================================================
!==============================================================================
! Save simulation data

    write(*,*) ''
    write(*,*) 'Umax=', umax

    i_mid = imax/2
    k_mid = kmax/2
    j_mid = jmax/2

    ! 1. Exportar dominio 3D completo (7 columnas: x, y, z, u, v, w, p)
    open(unit=10, file='Navier-Stokes_3D.dat')
    do k=1,kmax
        do j=1,jmax
            do i=1,imax
                write(10,'(7(ES24.16E3,1X))') &
                    (dble(i)-0.5d0)*dx, &
                    (dble(j)-0.5d0)*dy, &
                    (dble(k)-0.5d0)*dz, &
                    0.5d0*(u(i,j,k)+u(i-1,j,k)), &
                    0.5d0*(v(i,j,k)+v(i,j-1,k)), &
                    0.5d0*(w(i,j,k)+w(i,j,k-1)), &
                    p(i,j,k)
            end do
            write(10,*)
        end do
        write(10,*)
    end do
    close(10)

    ! 2. Exportar corte longitudinal en el plano medio z = zlength/2 (para mapas 2D x-y)
    open(unit=15, file='corte_xy.dat')
    do j=1,jmax
        do i=1,imax
            write(15,'(5(ES24.16E3,1X))') &
                (dble(i)-0.5d0)*dx, &
                (dble(j)-0.5d0)*dy, &
                0.5d0*(u(i,j,k_mid)+u(i-1,j,k_mid)), &
                0.5d0*(v(i,j,k_mid)+v(i,j-1,k_mid)), &
                p(i,j,k_mid)
        end do
        write(15,*)
    end do
    close(15)

    ! 3. Exportar corte transversal en el plano y-z a mitad del canal (paraboloide 3D)
    open(unit=25, file='corte_yz.dat')
    do k=1,kmax
        do j=1,jmax
            write(25,'(3(ES24.16E3,1X))') &
                (dble(j)-0.5d0)*dy, &
                (dble(k)-0.5d0)*dz, &
                0.5d0*(u(i_mid,j,k)+u(i_mid-1,j,k))
        end do
        write(25,*)
    end do
    close(25)

    ! 4. Exportar perfil de velocidad u(y) en el centro del canal (x_mid, z_mid)
    open(unit=20, file='perfil_parabola_y.dat')
    do j = 1, jmax
        y_pos = (dble(j)-0.5d0)*dy
        write(20, '(2E16.8)') y_pos, 0.5d0*(u(i_mid,j,k_mid)+u(i_mid-1,j,k_mid))
    end do
    close(20)

    ! 5. Exportar perfil de velocidad u(z) en el centro del canal (x_mid, j_mid)
    open(unit=30, file='perfil_parabola_z.dat')
    do k = 1, kmax
        z_pos = (dble(k)-0.5d0)*dz
        write(30, '(2E16.8)') z_pos, 0.5d0*(u(i_mid,j_mid,k)+u(i_mid-1,j_mid,k))
    end do
    close(30)

!==============================================================================
!==============================================================================
! Deallocate arrays

    deallocate(u)
    deallocate(v)
    deallocate(w)
    deallocate(p)
    deallocate(F)
    deallocate(G)
    deallocate(H)
    deallocate(rhs)

!==============================================================================
!==============================================================================
!==============================================================================
end program Navier_Stokes
!==============================================================================
!==============================================================================
!==============================================================================
!==============================================================================