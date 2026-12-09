module flow_mod
    use kind_mod, only: wp
    use constants, only: PI, UNSET
    use input_params, only: inputs_t
    use mesh_mod, only: mesh_t
    use interp_plane_mod 
    implicit none
    private
    public :: flow3D_t, flow2D_t, init_fine_flow, clean_fine_flow, flow2D, epsilon_column
    public :: read_generic_h5flow3D, init_coarse_flow, clean_coarse_flow

    type flow3D_t
        logical                             :: ext                              ! external file
        character(len=100)                  :: fname                            ! file name
        real, allocatable,dimension(:,:,:)  :: u, v,w, u_projected, c             ! 3D fields
        real, allocatable,dimension(:)      :: x, y, z                          ! coordinates
        integer                             :: nx, ny, nz                        ! coordinates
        real                                :: Xs, Ys, Zs, tau                ! source position in flow
    end type flow3D_t

    type flow2D_t
        real, allocatable, dimension (:)    :: utx, uty, ctx, cty, wtx, wty
        real, allocatable, dimension(:,:)   :: uKnot, wKnot
        real, allocatable, dimension(:,:)   :: cKnot
        real, allocatable,dimension(:,:)    :: u, v, w, c, epsilon, gamma, tau, m, n, n_eff ! flow quantities
        complex, allocatable, dimension(:,:) :: epsilon_eff
        real, allocatable,dimension(:,:)    :: h10,h12,h20,h22 ! flow quantities

        real, allocatable,dimension(:,:)    :: x, z                             ! coarse grid
        real                                :: Xs, Ys, Zs                ! WT position
        real                                :: u0
    end type flow2D_t

    type(flow2D_t) :: flow2D
    type(flow3D_t) :: flow3D

    ! per-frequency constants of epsilon_column (set by init_fine_flow)
    real(wp)    :: eta_air_f = 0.0_wp, eta_water_f = 0.0_wp
    complex(wp) :: eps_sb = (0.0_wp, 0.0_wp)

contains
    subroutine read_generic_h5flow3D(fname)
        use hdf5
        use utils_module, only: transpose_3D_matrix
        !implicit none

        ! input variables
        character(len=256), intent(in)                         :: fname
        !local variables
        integer                                                 :: nx, ny, nz 
        ! HDF5 variables
        integer(HID_T)                                          :: file_space, file_id, dset_id,dspace_id, memspace
        integer                                                 :: error,a
        logical                                                 :: exists
        character(len=10)                                       :: tau_str
        integer(HSIZE_T), dimension(3)                          :: dims, dims_u, dims_v, dims_w,dims_c, maxdims
        integer(HSIZE_T), dimension(1)                          :: dims_x, dims_y, dims_z
        real, allocatable, dimension(:,:,:)                     :: u_temp
        real, allocatable, dimension(:)                         :: p
        integer                                                 :: ii, jj


        ! open file 
        call h5open_f(error)
        call h5fopen_f (trim(fname), H5F_ACC_RDONLY_F, file_id, error)

        ! reading x array 
        ! ---------------------------------------------------------------------
        call h5lexists_f(file_id, 'x', exists, error)
        if (error /= 0) then
            print *, "Error: Failed to check existence of dataset x " 
            call h5fclose_f(file_id, error)
            stop
        end if

        if (exists) then
            call h5dopen_f(file_id, 'x', dset_id, error)
            call h5dget_space_f(dset_id,dspace_id,error)
            call h5sget_simple_extent_dims_f(dspace_id, dims_x, maxdims, error)
            nx = int(dims_x(1))

            if (.not. allocated(flow3D%x)) allocate(flow3D%x(nx))
            call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,flow3D%x, dims_x, error)
            call h5dclose_f(dset_id, error)
        else
            print *, "Error: Dataset x does not exist"
            ! Close the file
            call h5fclose_f(file_id, error)
            stop 
        end if

        ! reading y array 
        ! ---------------------------------------------------------------------
        call h5lexists_f(file_id, 'y', exists, error)
        if (error /= 0) then
            print *, "Error: Failed to check existence of dataset y " 
            call h5fclose_f(file_id, error)
            stop
        end if

        if (exists) then
            call h5dopen_f(file_id, 'y', dset_id, error)
            call h5dget_space_f(dset_id,dspace_id,error)
            call h5sget_simple_extent_dims_f(dspace_id, dims_y, maxdims, error)
            ny = int(dims_y(1))

            if (.not. allocated(flow3D%y)) allocate(flow3D%y(ny))
            call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,flow3D%y, dims_y, error)
            call h5dclose_f(dset_id, error)
        else
            print *, "Error: Dataset y does not exist"
            ! Close the file
            call h5fclose_f(file_id, error)
            stop 
        end if


        ! reading z array 
        ! ---------------------------------------------------------------------
        call h5lexists_f(file_id, 'z', exists, error)
        if (error /= 0) then
            print *, "Error: Failed to check existence of dataset z " 
            call h5fclose_f(file_id, error)
            stop
        end if

        if (exists) then
            call h5dopen_f(file_id, 'z', dset_id, error)
            call h5dget_space_f(dset_id,dspace_id,error)
            call h5sget_simple_extent_dims_f(dspace_id, dims_z, maxdims, error)
            nz = int(dims_z(1))

            if (.not. allocated(flow3D%z)) allocate(flow3D%z(nz))
            call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,flow3D%z, dims_z, error)
            call h5dclose_f(dset_id, error)
        else
            print *, "Error: Dataset z does not exist"
            ! Close the file
            call h5fclose_f(file_id, error)
            stop 
        end if

        dims = [dims_z(1), dims_y(1), dims_x(1)]

        ! Read not compulsory input (u, v, w, c)
        ! ---------------------------------------------------------------------------
        if (.not. allocated(flow3D%u)) allocate(flow3D%u(nx, ny, nz))
        if (.not. allocated(u_temp)) allocate(u_temp(nz, ny, nx))

        ! Read u 
        ! ---------------------------------------------------------------------------
        call h5lexists_f(file_id, 'u', exists, error)
        if (error /= 0) then
            call h5fclose_f(file_id, error)
            print*, "Failed to check existence of dataset u "
            stop
        end if

        if (exists) then
            call h5dopen_f(file_id, 'u', dset_id, error)
            call h5dget_space_f(dset_id,dspace_id,error)
            ! Get the filespace (how data is stored in the file)
            call h5dget_space_f(dset_id, file_space, error)
            call h5sget_simple_extent_dims_f(dspace_id, dims_u, maxdims, error)
            if (any(dims_u /= dims)) then 
                print *, "u array and x,y,z does not have the same dimension, uset to 0.0"
                print* , dims_u, dims
                flow3D%u = 0.0
            else 

            ! call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,u_temp, dims_u, error)
            call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,u_temp, dims_u, error)
            call h5dclose_f(dset_id, error)
            call transpose_3D_matrix(u_temp, flow3D%u)
            endif 
        else
            print *, "Dataset u does not exist, u set to 0.0"
            flow3D%u = 0.0
            ! Close the file
            call h5fclose_f(file_id, error)
        end if



        ! Read v
        ! ---------------------------------------------------------------------------
        if (.not. allocated(flow3D%v)) allocate(flow3D%v(nx, ny, nz))
        call h5lexists_f(file_id, 'v', exists, error)
        if (error /= 0) then
            print *, "Failed to check existence of dataset v " 
            flow3D%v = 0.0
        end if

        if (exists) then
            call h5dopen_f(file_id, 'v', dset_id, error)
            call h5dget_space_f(dset_id,dspace_id,error)
            call h5sget_simple_extent_dims_f(dspace_id, dims_v, maxdims, error)
            if (any(dims_v /= dims)) then 
                print *, "v array and (x,y,z) does not have the same dimension, vset to 0.0"
                flow3D%v = 0.0
            else 
                ! call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,u_temp, dims_u, error)
                call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,u_temp, dims_v, error)
                call h5dclose_f(dset_id, error)

                call transpose_3D_matrix(u_temp, flow3D%v)
            end if 
        else
            print *, "Dataset v does not exist, v set to 0.0"
            flow3D%v = 0.0
        end if


        ! Read W
        ! ---------------------------------------------------------------------------
        if (.not. allocated(flow3D%w)) allocate(flow3D%w(nx, ny, nz))
        call h5lexists_f(file_id, 'w', exists, error)
        if (error /= 0) then
            print *, "Failed to check existence of dataset w " 
            flow3D%w = 0.0
        end if

        if (exists) then
            call h5dopen_f(file_id, 'w', dset_id, error)
            call h5dget_space_f(dset_id,dspace_id,error)
            call h5sget_simple_extent_dims_f(dspace_id, dims_w, maxdims, error)
            if (any(dims_w /= dims)) then 
                print *, "w array and (x,y,z) does not have the same dimension, w set to 0.0"
                flow3D%w = 0.0
            else 
                ! call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,u_temp, dims_u, error)
                call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,u_temp, dims_w, error)
                call h5dclose_f(dset_id, error)

                call transpose_3D_matrix(u_temp, flow3D%w)
            end if 
        else
            print *, "Dataset w does not exist, w set to 0.0"
            flow3D%w = 0.0
        end if

        ! Read c
        ! ---------------------------------------------------------------------------
        if (.not. allocated(flow3D%c)) allocate(flow3D%c(nx, ny, nz))
        call h5lexists_f(file_id, 'c', exists, error)
        if (error /= 0) then
            print *, "Failed to check existence of dataset c "
            flow3D%c = UNSET
        end if

        if (exists) then
            call h5dopen_f(file_id, 'c', dset_id, error)
            call h5dget_space_f(dset_id,dspace_id,error)
            call h5sget_simple_extent_dims_f(dspace_id, dims_c, maxdims, error)
            if (any(dims_c /= dims_u)) then
                print *, "u array and c does not have the same dimension, c set to c0"
                flow3D%c = UNSET
            else 

                ! call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,u_temp, dims_u, error)
                call h5dread_f(dset_id, H5T_NATIVE_DOUBLE,u_temp, dims_c, error)
                call h5dclose_f(dset_id, error)

                call transpose_3D_matrix(u_temp, flow3D%c)
            end if 
        else
            print *, "Dataset c does not exist, c will be set to c0"
            flow3D%c = UNSET
        end if
        ! Close the file
        call h5fclose_f(file_id, error)
        ! Close FORTRAN interface.
        call h5close_f(error)

        deallocate(u_temp)
        flow3D%nx = nx
        flow3D%ny = ny
        flow3D%nz = nz
    end subroutine read_generic_h5flow3D


    subroutine init_coarse_flow(tau, cfg, mesh)
        use interp_plane_mod 
        use constants, only:pi, kappa,  unset
        implicit none
        real(wp), intent(in) :: tau
        type(inputs_t), intent(in)  :: cfg
        type(mesh_t), intent(in) :: mesh

        real(wp) :: tau_rad 
        real(wp), allocatable :: u_projected(:,:,:)
        integer :: ii, kk

        
        tau_rad = tau * pi / 180.0_wp

        ! initialize 2D fields 
        allocate(flow2D%u(mesh%nx_coarse, mesh%nz_coarse))
        allocate(flow2D%c(mesh%nx_coarse, mesh%nz_coarse)) 
        allocate(u_projected(flow3D%nx, flow3D%ny, flow3D%nz)) 

        ! interpolate 3D fields to 2D planes 
        if (cfg%external_flow) then 
            u_projected = cosd(tau) * flow3D%u  + sind(tau)  * flow3D%v

            if (flow3D%nx==1 .and. flow3D%ny==1) then 
                print*, "Interpolating from 1D profile"
                call interp_to_plane(u_projected(1,1,:), flow3D%z, 2, &
                            mesh%x_coarse, mesh%z_coarse, flow2D%u)
                call interp_to_plane(flow3D%c(1,1,:), flow3D%z, 2, &
                            mesh%x_coarse, mesh%z_coarse, flow2D%c)
            else if (flow3D%ny==1) then 
                print*, "Interpolating from 2D flow field"
                call interp_to_plane(u_projected(:,1,:), flow3D%x, flow3D%z, &
                            mesh%x_coarse, mesh%z_coarse, cfg%Xs_flow, flow2D%u)
                call interp_to_plane(flow3D%c(:,1,:), flow3D%x, flow3D%z, &
                            mesh%x_coarse, mesh%z_coarse, cfg%Xs_flow, flow2D%c)
            else 
                print*, "Interpolating from 3D flow field"
                call interp_to_plane(u_projected, flow3D%x, flow3D%y, flow3D%z, &
                            mesh%x_coarse, mesh%z_coarse, tau, cfg%Xs_flow, cfg%Ys_flow, flow2D%u)

                call interp_to_plane(flow3D%c, flow3D%x, flow3D%y, flow3D%z, &
                            mesh%x_coarse, mesh%z_coarse, tau, cfg%Xs_flow, cfg%Ys_flow, flow2D%c)
            endif 

            ! clip wind speed to 0.0 below interface 
            ! where (mesh%water_coarse) flow2D%u = 0.0


                if (any(flow2D%c == UNSET)) then 
                    print*, "setting c profile to c_air and c_water default"

                    where (mesh%water_coarse)
                        flow2D%c = cfg%c_water
                    elsewhere 
                        flow2D%c = cfg%c_air
                    end where 
                end if
        
        ! compute analytical flow if set in cfg 
        else 
            ! constant c 
            where (mesh%water_coarse)
                flow2D%c = cfg%c_water
            elsewhere 
                flow2D%c = cfg%c_air
            end where 

            ! compute u profile  /
            if (cfg%power) then 
                do kk=1, mesh%nx_coarse
                do ii=mesh%js_coarse(kk)+1, mesh%nz_coarse
                flow2D%c(kk, ii) = flow2D%c(kk, ii) + cfg%u_ref*((mesh%z_coarse(ii)-mesh%xi_coarse(kk))/cfg%z_ref)**cfg%alpha
                enddo
                enddo

            elseif (cfg%logarithmic) then
                do kk=1,mesh%nx_coarse
                do ii=mesh%js_coarse(kk)+1, mesh%nz_coarse
                flow2D%c(kk, ii) = flow2D%c(kk, ii) + cfg%u_ref/kappa * log(mesh%z_coarse(ii)/cfg%z_roughness)
                enddo
                enddo
            elseif (cfg%uniform) then 
                do kk=1,mesh%nx_coarse
                flow2D%c(kk, mesh%js_coarse(kk)+1:mesh%nz_coarse)= flow2D%c(kk, mesh%js_coarse(kk)+1:mesh%nz_coarse) + cfg%u_ref
                enddo
            endif
        endif 
    end subroutine 

    subroutine clean_coarse_flow()
        implicit none
        deallocate(flow2D%c)
        deallocate(flow2D%u)
    end subroutine


    ! Per-frequency constants of the effective permittivity (EWAPE_v2).
    ! epsilon_eff is no longer stored on the (nz, nx) fine grid: each column is built by
    ! epsilon_column when the march needs it (memory O(nz) instead of O(nz nx)).
    subroutine init_fine_flow(cfg, mesh, f)
        use constants, only: pi
        use atm_abs_mod
        implicit none
        type(inputs_t), intent(in) :: cfg
        type(mesh_t),   intent(in) :: mesh
        real(wp),       intent(in) :: f
        real(wp) :: alpha_air, alpha_water, eta_sb

        eta_air_f = 0.0_wp
        eta_water_f = 0.0_wp
        if (.not. cfg%external_flow) then
            if (cfg%abs_air) then
                alpha_air = atm_abs_air(cfg%T0, cfg%p0, cfg%rh, f)
                eta_air_f = alpha_air / (20 * log10(exp(1.0_wp)) * 2* pi * f /cfg%c_air)
                print*, "alpha_air, eta_air = ", alpha_air, eta_air_f
            endif
            if (cfg%abs_water) then
                alpha_water = atm_abs_water( f)
                eta_water_f = alpha_water / (20 * log10(exp(1.0_wp)) * 2* pi * f /cfg%c_water)
                print*, "alpha_water, eta_water = ", alpha_water, eta_water_f
            endif
        endif

        ! sediment (seabed_type 3): z <= -H, fluid half-space with attenuation alpha_p
        eps_sb = (0.0_wp, 0.0_wp)
        if (cfg%seabed_type == 3) then
            eta_sb = cfg%alpha_p / (40.0_wp*pi*log10(exp(1.0_wp)))
            eps_sb = (cfg%c_ref/cfg%cp_sb*(1 + cmplx(0.0_wp, eta_sb, wp)))**2 - 1
        endif
    end subroutine


    ! Effective permittivity of the range column ii (fine grid), same formulas as EWAPE v1:
    !   eps = (c_ref / c (1 + i eta))^2 - 1, water below xi(ii), air above (+ wind profile),
    !   sediment value on the nodes 1..jb (seabed_type 3).
    subroutine epsilon_column(ii, cfg, mesh, eps)
        use constants, only: kappa
        implicit none
        integer,        intent(in)  :: ii
        type(inputs_t), intent(in)  :: cfg
        type(mesh_t),   intent(in)  :: mesh
        complex(wp),    intent(out) :: eps(:)
        real(wp) :: c, u, eta
        integer  :: kk

        do kk = 1, mesh%nz
            if (mesh%z(kk) <= mesh%xi(ii)) then           ! water
                c = cfg%c_water
                u = 0.0_wp
                eta = eta_water_f
            else                                          ! air
                c = cfg%c_air
                eta = eta_air_f
                if (cfg%external_flow) then
                    u = coarse_bilinear(flow2D%u, mesh, mesh%x(ii), mesh%z(kk))
                else if (cfg%power) then
                    u = cfg%u_ref*((mesh%z(kk)-mesh%xi(ii))/cfg%z_ref)**cfg%alpha
                else if (cfg%logarithmic) then
                    u = cfg%u_ref/kappa * log(mesh%z(kk)/cfg%z_roughness)
                else if (cfg%uniform) then
                    u = cfg%u_ref
                else
                    u = 0.0_wp
                endif
            endif
            eps(kk) = (cfg%c_ref/(c + u)*(1 + cmplx(0.0_wp, eta, wp)))**2 - 1
        end do
        if (cfg%seabed_type == 3) eps(1:mesh%jb) = eps_sb
    end subroutine


    ! Bilinear interpolation of a coarse (output grid) field at (x, z); clamped at the edges.
    ! Replaces the full-plane interp_to_plane of v1 (external flow only).
    pure real(wp) function coarse_bilinear(fld, mesh, x, z) result(v)
        real, intent(in) :: fld(:,:)
        type(mesh_t), intent(in) :: mesh
        real(wp), intent(in) :: x, z
        real(wp) :: tx, tz
        integer :: i, k

        tx = (x - mesh%x_coarse(1)) / mesh%dx_coarse
        i  = min(max(int(floor(tx)) + 1, 1), mesh%nx_coarse - 1)
        tx = min(max(tx - (i - 1), 0.0_wp), 1.0_wp)
        tz = (z - mesh%z_coarse(1)) / mesh%dz_coarse
        k  = min(max(int(floor(tz)) + 1, 1), mesh%nz_coarse - 1)
        tz = min(max(tz - (k - 1), 0.0_wp), 1.0_wp)
        v = (1-tx)*(1-tz)*fld(i, k) + tx*(1-tz)*fld(i+1, k) + (1-tx)*tz*fld(i, k+1) + tx*tz*fld(i+1, k+1)
    end function


    subroutine clean_fine_flow()
        implicit none
    end subroutine
end module
