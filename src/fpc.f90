!!=============================================================================!
!!*JET-PLUME                                                                *!!
!!Judging Energy Transfer in a Plasma in a Linear Uniform Magnetized Environ.!!
!!                                                                           !!
!!Kristopher Klein (main author of PLUME)                                    !!
!!kris.klein@gmail.com                                                       !!
!!Lunar and Planetary Laboratory, University of Arizona                      !!
!!                                                                           !!
!!*lin fpc routines                                                          !!
!!Collin Brown (author of FPC routine in PLUME)                              !!
!!collin.crbrown@gmail.com or collbrown@uiowa.edu                            !!
!!University of Iowa                                                         !!
!=============================================================================!
!=============================================================================!
module fpc
  use vars, only: emit_warning, path_buffer
  !! Perturbed distribution function calculation from eigenfunctions and
  !! associated routines to calculate the FPC from it

   implicit none
   private :: calc_fs1, calc_wparth
   public :: compute_fpc_gyro, compute_fpc_cart

   real :: bs_last = 0.0
  !! Last Bessel function argument, used to store repeated calculations for efficiency
   real, allocatable :: jbess(:)
  !! Regular (i.e. not the modified used elsewhere) Bessel functions, stored for efficiency

contains

   !------------------------------------------------------------------------------
   !                           Collin Brown and Greg Howes, 2023
   !------------------------------------------------------------------------------
   subroutine compute_fpc_cart(wrootindex)
      !! Computes the FPC associated with the linear fs1 and eigenfunction
      !! response on a square cartesian grid and writes FPC to file
      use vars, only: betap=>solver_betap, kperp=>solver_kperp, kpar=>solver_kpar
      use vars, only: vtp=>solver_vtp, nspec, spec=>solver_spec, susc
      use vars, only: vxmin, vxmax, vymin, vymax, vzmin, vzmax, delv, nbesmax
      use vars, only: elecdircontribution
      use vars, only: wroots, nroots
      use vars, only: outputName, dataName
      use vars, only: computemoment, EpsilonSokhotski_Plemelj, vxshift, vyshift, vzshift

      use vars, only: has_cold_species
      use disprels, only: calc_eigen, rtsec, disp

      integer, intent(in) :: wrootindex
      !! Index of the root to compute fs1 and FPC for

      character(path_buffer) :: filename
      !! Output File name

      character(path_buffer) :: outputPath
      !! Output folder

      character(path_buffer) :: cmd
      !! Varaible to store command line commands

      real    :: vxi, vyi, vzi
      !! normalized velocity space current value in loop
      !!(note: vx, vy, vz corresponds to vperp1,vperp2,vpar, but we use 'x','y','z' as convention)

      integer :: vxindex, vyindex, vzindex
      !! loop counters

      real    :: vmax3rdval
      !! sampled range when computing projection

      complex :: omega
      !!Complex Frequency

      real    :: wi, gi
      !! Freq and Damping of initial guess

      complex :: ominit
      !! Complex Frequency initial guess

      complex :: om1, om2
      !! Bracket Values

      integer :: iflag
      !! Flag for Root search

      real, parameter :: tol = 1.0E-13
      !! Root Search Tolerance

      real, parameter :: prec = 1.E-7
      !! Root Finding precision

      integer :: numstepvx, numstepvy, numstepvz
      !! total number of steps in loop

      logical :: ex
      !! used to check if results directory exists

      complex, dimension(1:3)       :: ef, bf
      !! E, B eigenfunction values (all 3 components)

      complex, dimension(1:nspec)     :: ns
      !! analytic (i.e. from PLUME not JET-PLUME) density eigenfunction (all species)

      complex, dimension(1:3, 1:nspec) :: Us
      !! analytic (i.e. from PLUME not JET-PLUME) velocity eigenfunction
      !!(all species; all 3 componets per specie) normalized to c Ex/B0
      !!(where Ex/B0 will be one until we add ability to manually set)

      !Heating (Required parameters of calc eigen)
      real, dimension(1:nspec) :: Ps
      !! Power into/out of species

      !real, dimension(1:4, 1:nspec) :: Ps_split
      !! Power into/out of species (Tensor that holds different channels (TTD, LD, CD))
      !! Deprecated

      real, dimension(1:7, 1:nspec) :: Ps_split
      !! Power into/out of species updated by Greg G Howes to include off diagnal components

      real :: Ew
      !! wave energy

      !loop counter/ loop parameters
      integer :: is
      !! species counter

      integer :: idir
      !! debug component contribution counter

      complex    :: tempux1val
      !! debug temp val that holds susc tensor current contribution to renormalize

      complex    :: tempux2val
      !! debug temp val that holds susc tensor current contribution to renormalize

      complex    :: tempux3val
      !! debug temp val that holds susc tensor current contribution to renormalize

      complex    :: tempuy1val
      !! debug temp val that holds susc tensor current contribution to renormalize

      complex    :: tempuy2val
      !! debug temp val that holds susc tensor current contribution to renormalize

      complex    :: tempuy3val
      !! debug temp val that holds susc tensor current contribution to renormalize

      complex    :: tempuz1val
      !! debug temp val that holds susc tensor current contribution to renormalize

      complex    :: tempuz2val
      !! debug temp val that holds susc tensor current contribution to renormalize

      complex    :: tempuz3val
      !! debug temp val that holds susc tensor current contribution to renormalize

      integer :: unit_s
      !! out file unit counter

      real :: start, finish
      !! debug/test to measure runtime of function

      !arrays that hold values on grid for efficiency
      real, allocatable, dimension(:) :: vvx, vvy, vvz
      !! Velocity grid values (norm: w_par_s)

      integer :: ivx, ivy, ivz
      !! Index for each velocity dimension

      integer :: ivxmin, ivxmax, ivymin, ivymax, ivzmin, ivzmax
      !! Index limits

      real, allocatable, dimension(:, :, :, :) :: fs0
      !! Dimensionless equilibrium fs0

      complex, allocatable, dimension(:, :, :, :) :: fs1
      !! Perturbed Dist for all species

      complex, allocatable, dimension(:, :, :, :) :: fs1_SP
      !! Perturbed Dist for all species with epsilon term related to Sokhotski–Plemelj
      !! theorem to compute moments. Only used is computemoments is true

      real, allocatable, dimension(:)  :: hatV_s
      !!Flow normalized to wpar_s

      real :: vperp
      !! Perpendicular velocity

      real :: phi
      !! Gyrophase angle (azimuthal)

      complex, allocatable, dimension(:, :, :, :) :: dfs1dvx, dfs1dvy, dfs1dvz
      !! Derivatives

      real, allocatable, dimension(:, :, :, :) :: corex, corey, corez
      !! 3V Correlations

      real, allocatable, dimension(:, :, :) :: corex_xy, corex_xz, corex_zy
      !! 2V Corrs

      real, allocatable, dimension(:, :, :) :: corey_xy, corey_xz, corey_zy
      !! 2V Corrs

      real, allocatable, dimension(:, :, :) :: corez_xy, corez_xz, corez_zy
      !! 2V Corrs

      complex, allocatable, dimension(:, :, :) :: fs1_xy, fs1_xz, fs1_zy
      !! 2V fs1

      logical :: useOnlyReferenceWpar
      !! if true, will use wparR and input ratios to computed the needed wparS for fs1 moments
      !! While using only wparR is possible (and seems less 'forceful' in ensuring normalization consistency)
      !! it only works when the reference species and other species have comparable numerical error, which typically is not true.
      !! Testing in specific domains yields good results, but these domains are often nonphysical...
      !! By using each species to compute the wparS, we are able to (somewhat better) absorb the distint error for each species 

      complex, allocatable, dimension(:) :: ns1
      !! Density Fluctuation from numerical moment of fs1

      complex, allocatable, dimension(:, :) :: us1
      !! Fluid Velocity Fluctuation from numerical moment of fs1 normalized to c Ex/B0

      complex, allocatable, dimension(:, :, :) :: Pi1ij_over_f00s
      !! Normalized Pressure tensor fluctation (related to 2nd mom of fs1)

      complex                              :: Pi1ij_over_f00s_temp_element
      !! temp value to pass to function to compute Pressure tensor fluctation element to then put into array

      real, allocatable, dimension(:) :: jxex, jyey, jzez
      !! int_v 3V Correlations

      integer :: jj
      !! Index

      character(100)  :: fmt
      !! Eigenfunction Output Format

      real :: delv3
      !! delv^3

      real :: pi
      !! 3.1415....

      real :: eeuler
      !! eulers number

      complex    :: exbar
      !! amplitude factor of fs1

      integer  ::unit_number
      !! for writing to files

      complex :: wparth
      !! dimensional reference species par thermal velocity

      complex :: wIs
      !! dimensional species thermal velocity (either par or perp as needed)

      real :: fs0val


      if (has_cold_species()) error stop 'ERROR: cold-fluid FPC diagnostics are unavailable in Stage 2.'

      exbar = sqrt(betap)/vtp*(1.0, 0.)
      eeuler = EXP(1.0)

      pi = 4.0*ATAN(1.0)

      delv3 = delv*delv*delv

      ex = .true.
      if (ex) then
         write (*, *) "Assuming data folder already exists..."
      else
         write (*, *) "Creating data folder for output..."
         write (*, *) 'mkdir data'
         CALL system('mkdir data')
         write (*, *) "Saving output to data folder..."
      end if

      write (outputPath, *) 'data/', trim(dataName)
      ex = .true.
      if (ex) then
         write (*, *) "assuming subfolder ", trim(dataName), " already exists"
      else
         write (*, *) "Creating data subfolder ", trim(dataName)
         write (cmd, *) 'mkdir ', trim(outputPath)
         write (*, *) cmd
         CALL system(cmd)
         write (*, *) "Saving to data subfolder ", trim(dataName)
      end if

      !Grab dispersion relation solution
      wi = wroots(1, wrootindex)
      gi = wroots(2, wrootindex)
      ominit = cmplx(wi, gi)
      om1 = ominit*(1.-prec)
      om2 = ominit*(1.+prec)

      ! Refine Omega Value
      iflag = 0
      omega = rtsec(disp, om1, om2, tol, iflag)
      omega = ominit

      call calc_eigen(omega, ef, bf, Us, ns, Ps, Ps_split, .true., .true.)

      if (ABS(aimag(omega)) .gt. 1./eeuler) then
         call emit_warning(' '//'WARNING: damping term of omega is stronger than 1/eeuler')
         call emit_warning(' '//'The assumptions made to derive the FPC (see appendix B of Brown et al 2025)')
         call emit_warning(' '//'might be significantly incorrect (although this cutoff is somewhat arbitrary)!')
      end if

      !==============================================================================
      ! Create Velocity grid and allocate variables
      !==============================================================================

      ! Create velocity grid variables: vvx,vvy,vvz
      ! NOTE: All (x,y,z) velocity values are normalized to species parallel thermal velocity
      ! NOTE: Code below assumes max.min values are integer multiples of delv (if not, throw warning flag!)
      ivxmin = int(vxmin/delv)
      if (real(ivxmin) .ne. vxmin/delv) then
         call emit_warning(' '//'WARNING: vxmin not integer multiple of delv')
      end if
      ivxmax = int(vxmax/delv)
      if (real(ivxmax) .ne. vxmax/delv) then
         call emit_warning(' '//'WARNING: vxmax not integer multiple of delv')
      end if
      ivymin = int(vymin/delv)
      if (real(ivymin) .ne. vymin/delv) then
         call emit_warning(' '//'WARNING: vymin not integer multiple of delv')
      end if
      ivymax = int(vymax/delv)
      if (real(ivymax) .ne. vymax/delv) then
         call emit_warning(' '//'WARNING: vymax not integer multiple of delv')
      end if
      ivzmin = int(vzmin/delv)
      if (real(ivzmin) .ne. vzmin/delv) then
         call emit_warning(' '//'WARNING: vzmin not integer multiple of delv')
      end if
      ivzmax = int(vzmax/delv)
      if (real(ivzmax) .ne. vzmax/delv) then
         call emit_warning(' '//'WARNING: vzmax not integer multiple of delv')
      end if

      !Allocate velocity grid variables
      allocate (vvx(ivxmin:ivxmax)); vvx(:) = 0.
      allocate (vvy(ivymin:ivymax)); vvy(:) = 0.
      allocate (vvz(ivzmin:ivzmax)); vvz(:) = 0.
      !Populate velocity grid values
      do ivx = ivxmin, ivxmax
         vvx(ivx) = real(ivx)*delv+vxshift
      end do
      do ivy = ivymin, ivymax
         vvy(ivy) = real(ivy)*delv+vyshift
      end do
      do ivz = ivzmin, ivzmax
         vvz(ivz) = real(ivz)*delv+vzshift
      end do

      !Allocate fs1 and fs0 variables
      allocate (fs0(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec))
      fs0(:, :, :, :) = 0.
      allocate (fs1(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec))
      fs1(:, :, :, :) = 0.

      if (computemoment) then
         allocate (fs1_SP(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec))
         fs1_SP = 0.
      end if

      !Allocate Bessel function values
      allocate (jbess(-nbesmax - 1:nbesmax + 1)); jbess(:) = 0.

      !Allocate drift velocity in normalized units
      allocate (hatV_s(nspec))

      !=============================================================================
      ! END Create Velocity grid and allocate variables
      !=============================================================================

      !=============================================================================
      ! Calculate fs0 and fs1 on (vx,vy,vz) grid
      !=============================================================================

      !Loop over (vx,vy,vz) grid and compute fs0 and fs1
      do is = 1, nspec
         !Create variable for parallel flow velocity normalized to
         !       species parallel thermal speed
         hatV_s(is) = spec(is)%vv_s*sqrt(spec(is)%tau_s/(spec(is)%mu_s*betap))
         do ivx = ivxmin, ivxmax
            do ivy = ivymin, ivymax
               vperp = sqrt(vvx(ivx)*vvx(ivx) + vvy(ivy)*vvy(ivy))
               do ivz = ivzmin, ivzmax
                  !Compute dimensionless equilibrium Distribution value, fs0
                  fs0(ivx, ivy, ivz, is) = fs0hat(vperp, vvz(ivz), hatV_s(is), spec(is)%alph_s)
                  !Compute perturbed  Distribution value, fs1
                  phi = ATAN2(vvy(ivy), vvx(ivx))
                  if (computemoment) then
                     call calc_fs1(omega, vperp, vvz(ivz), phi, ef, bf, hatV_s(is), spec(is)%q_s, spec(is)%alph_s, &
                                   spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s, elecdircontribution, &
                                   (1., 0.), fs0(ivx, ivy, ivz, is), fs1_SP(ivx, ivy, ivz, is), &
                                   EpsilonSokhotski_Plemelj,spec(is)%nu_ns)
                     !We fs1_sp to correctly compute jiEi = int CorEi d3v with residual!
                     fs1(ivx, ivy, ivz, is) = fs1_SP(ivx, ivy, ivz, is) 
                  else
                     call calc_fs1(omega, vperp, vvz(ivz), phi, ef, bf, hatV_s(is), spec(is)%q_s, spec(is)%alph_s, &
                                spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s, elecdircontribution, &
                                (1., 0.), fs0(ivx, ivy, ivz, is), fs1(ivx, ivy, ivz, is), 0.,spec(is)%nu_ns)
                  end if
               end do
            end do
         end do
      end do
      !=============================================================================
      ! End Calculate fs0 and fs1 on (vx,vy,vz) grid
      !=============================================================================

      !=============================================================================
      ! Calculate velocity derivatives of fs1
      !=============================================================================
      allocate (dfs1dvx(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec))
      dfs1dvx = 0.
      allocate (dfs1dvy(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec))
      dfs1dvy = 0.
      allocate (dfs1dvz(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec))
      dfs1dvz = 0.

      do is = 1, nspec
         !dfs1/dvx-------------------------------------------------------
         do ivz = ivzmin, ivzmax
            do ivy = ivymin, ivymax
               !First point: 1st order Finite difference
               dfs1dvx(ivxmin, ivy, ivz, is) = (fs1(ivxmin + 1, ivy, ivz, is) - fs1(ivxmin, ivy, ivz, is))/&
                    (vvx(ivxmin + 1) - vvx(ivxmin)); 
               !Loop: 2nd order Centered Finite difference
               do ivx = ivxmin + 1, ivxmax - 1
                  dfs1dvx(ivx, ivy, ivz, is) = (fs1(ivx + 1, ivy, ivz, is) - fs1(ivx - 1, ivy, ivz, is))/&
                       (vvx(ivx + 1) - vvx(ivx - 1)); 
               end do
               !Last point: 1st order Finite difference
               dfs1dvx(ivxmax, ivy, ivz, is) = (fs1(ivxmax, ivy, ivz, is) - fs1(ivxmax - 1, ivy, ivz, is))/&
                    (vvx(ivxmax) - vvx(ivxmax - 1)); 
            end do
         end do
         !dfs1/dvy-------------------------------------------------------
         do ivz = ivzmin, ivzmax
            do ivx = ivxmin, ivxmax
               !First point: 1st order Finite difference
               dfs1dvy(ivx, ivymin, ivz, is) = (fs1(ivx, ivymin + 1, ivz, is) - fs1(ivx, ivymin, ivz, is))/&
                    (vvy(ivymin + 1) - vvy(ivymin)); 
               !Loop: 2nd order Centered Finite difference
               do ivy = ivymin + 1, ivymax - 1
                  dfs1dvy(ivx, ivy, ivz, is) = (fs1(ivx, ivy + 1, ivz, is) - fs1(ivx, ivy - 1, ivz, is))/&
                       (vvy(ivy + 1) - vvy(ivy - 1)); 
               end do
               !Last point: 1st order Finite difference
               dfs1dvy(ivx, ivymax, ivz, is) = (fs1(ivx, ivymax, ivz, is) - fs1(ivx, ivymax - 1, ivz, is))/&
                    (vvy(ivymax) - vvy(ivymax - 1)); 
            end do
         end do
         !dfs1/dvz-------------------------------------------------------
         do ivy = ivymin, ivymax
            do ivx = ivxmin, ivxmax
               !First point: 1st order Finite difference
               dfs1dvz(ivx, ivy, ivzmin, is) = (fs1(ivx, ivy, ivzmin + 1, is) - fs1(ivx, ivy, ivzmin, is))/&
                    (vvz(ivzmin + 1) - vvz(ivzmin)); 
               !Loop: 2nd order Centered Finite difference
               do ivz = ivzmin + 1, ivzmax - 1
                  dfs1dvz(ivx, ivy, ivz, is) = (fs1(ivx, ivy, ivz + 1, is) - fs1(ivx, ivy, ivz - 1, is))/&
                       (vvz(ivz + 1) - vvz(ivz - 1)); 
               end do
               !Last point: 1st order Finite difference
               dfs1dvz(ivx, ivy, ivzmax, is) = (fs1(ivx, ivy, ivzmax, is) - fs1(ivx, ivy, ivzmax - 1, is))/&
                    (vvz(ivzmax) - vvz(ivzmax - 1)); 
            end do
         end do
      end do
      !=============================================================================
      ! END Calculate velocity derivatives of fs1
      !=============================================================================

      !=============================================================================
      ! Calculate 3V CEx, CEy, CEz Correlations
      !=============================================================================
      allocate (corex(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec)); corex = 0.
      allocate (corey(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec)); corey = 0.
      allocate (corez(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec)); corez = 0.

      !Loop over (vx,vy,vz) grid and compute CEx, CEy, CEz Correlations
      do is = 1, nspec
         do ivx = ivxmin, ivxmax
            do ivy = ivymin, ivymax
               do ivz = ivzmin, ivzmax
                  ! CEx
                  corex(ivx, ivy, ivz, is) = -spec(is)%q_s*0.5*vvx(ivx)*vvx(ivx)*0.5*&
                       (CONJG(dfs1dvx(ivx, ivy, ivz, is))*ef(1) &
                       + dfs1dvx(ivx, ivy, ivz, is)*CONJG(ef(1)))

                  ! CEy
                  corey(ivx, ivy, ivz, is) = -spec(is)%q_s*0.5*vvy(ivy)*vvy(ivy)*0.5*&
                       (CONJG(dfs1dvy(ivx, ivy, ivz, is))*ef(2) &
                       + dfs1dvy(ivx, ivy, ivz, is)*CONJG(ef(2)))

                  ! CEz
                  corez(ivx, ivy, ivz, is) = -spec(is)%q_s*0.5*vvz(ivz)*vvz(ivz)*0.5*&
                       (CONJG(dfs1dvz(ivx, ivy, ivz, is))*ef(3) &
                       + dfs1dvz(ivx, ivy, ivz, is)*CONJG(ef(3)))

               end do
            end do
         end do
      end do
   
      !=============================================================================
      ! END Calculate 3V CEx, CEy, CEz Correlations
      !=============================================================================

      !=============================================================================
      ! Reduce to 2V fs1 and 2V CEx, CEy, CEz Correlations
      !=============================================================================
      !Perturbed Distribution------------------------------------------------
      allocate (fs1_xy(ivxmin:ivxmax, ivymin:ivymax, 1:nspec)); fs1_xy = 0.
      allocate (fs1_xz(ivxmin:ivxmax, ivzmin:ivzmax, 1:nspec)); fs1_xz = 0.
      allocate (fs1_zy(ivzmin:ivzmax, ivymin:ivymax, 1:nspec)); fs1_zy = 0.

      !Reduce Distribution
      fs1_xy(:, :, :) = sum(fs1(:, :, :, :), 3)*delv
      fs1_xz(:, :, :) = sum(fs1(:, :, :, :), 2)*delv
      fs1_zy(:, :, :) = sum(fs1(:, :, :, :), 1)*delv !NOTE: Assumes nvy=nvz!

      !Transpose zy reductions to correct array ordering: (vz,vy) instead of (vy,vz)
      do is = 1, nspec
         fs1_zy(:, :, is) = transpose(fs1_zy(:, :, is))
      end do

      !Correlations---------------------------------------------------------
      allocate (corex_xy(ivxmin:ivxmax, ivymin:ivymax, 1:nspec)); corex_xy = 0.
      allocate (corex_xz(ivxmin:ivxmax, ivzmin:ivzmax, 1:nspec)); corex_xz = 0.
      allocate (corex_zy(ivzmin:ivzmax, ivymin:ivymax, 1:nspec)); corex_zy = 0.
      allocate (corey_xy(ivxmin:ivxmax, ivymin:ivymax, 1:nspec)); corey_xy = 0.
      allocate (corey_xz(ivxmin:ivxmax, ivzmin:ivzmax, 1:nspec)); corey_xz = 0.
      allocate (corey_zy(ivzmin:ivzmax, ivymin:ivymax, 1:nspec)); corey_zy = 0.
      allocate (corez_xy(ivxmin:ivxmax, ivymin:ivymax, 1:nspec)); corez_xy = 0.
      allocate (corez_xz(ivxmin:ivxmax, ivzmin:ivzmax, 1:nspec)); corez_xz = 0.
      allocate (corez_zy(ivzmin:ivzmax, ivymin:ivymax, 1:nspec)); corez_zy = 0.

      !Reduce Correlations
      corex_xy(:, :, :) = sum(corex(:, :, :, :), 3)*delv
      corex_xz(:, :, :) = sum(corex(:, :, :, :), 2)*delv
      corex_zy(:, :, :) = sum(corex(:, :, :, :), 1)*delv !NOTE: Assumes nvy=nvz!
      corey_xy(:, :, :) = sum(corey(:, :, :, :), 3)*delv
      corey_xz(:, :, :) = sum(corey(:, :, :, :), 2)*delv
      corey_zy(:, :, :) = sum(corey(:, :, :, :), 1)*delv !NOTE: Assumes nvy=nvz!
      corez_xy(:, :, :) = sum(corez(:, :, :, :), 3)*delv
      corez_xz(:, :, :) = sum(corez(:, :, :, :), 2)*delv
      corez_zy(:, :, :) = sum(corez(:, :, :, :), 1)*delv !NOTE: Assumes nvy=nvz!

      !Transpose zy reductions to correct array ordering: (vz,vy) instead of (vy,vz)
      !NOTE: Assumes nvy=nvz!
      do is = 1, nspec
         corex_zy(:, :, is) = transpose(corex_zy(:, :, is))
         corey_zy(:, :, is) = transpose(corey_zy(:, :, is))
         corez_zy(:, :, is) = transpose(corez_zy(:, :, is))
      end do
      !=============================================================================
      ! END Reduce to 2V CEx, CEy, CEz Correlations
      !=============================================================================

      !=============================================================================
      ! Integrate Distribution and Correlations over velocity
      !=============================================================================
      if (computemoment) then
         !allocate output arrays
         allocate (ns1(nspec)); ns1 = 0.
         allocate (us1(3, nspec)); us1 = 0.
         allocate (jxex(nspec)); jxex = 0.
         allocate (jyey(nspec)); jyey = 0.
         allocate (jzez(nspec)); jzez = 0.

         !Integrate 0th moment
         !Note: one *MUST* have eps != 0 in the denominator of from 1/(A-B v+i eps)
         ! OR add the residual of this PV integral. We choose the first as it was easier to implement
         !In general, ep
         if (abs(EpsilonSokhotski_Plemelj) < 0.0001) then
            block
               character(2048) :: warning_text
               write (warning_text, *) 'WARNING: either epsilon is zero or too small! EpsilonSokhotski_Plemelj = ', &
                 EpsilonSokhotski_Plemelj
               call emit_warning(trim(warning_text))
            end block
            write (*, *) 'It is strongly suggested you change the value of EpsilonSokhotski_Plemelj in the vars.f90 file!'
         end if

         do is = 1, nspec
            if(useOnlyReferenceWpar) then
               !we can either relate wperps to wperpR or calculate each separately! Both have pros and cons depending on numerical integral...
               call calc_wparth(omega, wparth, 1, ef) 
            else
               !This is numerically better but is more 'forceful'
               call calc_wparth(omega, wparth, is, ef) 
            endif

            fs0val = 1./pi**1.5 !Note that other terms cancel out leaving just pi**3/2)
            !That is, be careful about delv3 wperp factors here, which have cancelled in current form but may not

            ! Density Fluctuation: Zeroth Moment of delta f
            ns1(is) = (0., 0.)
            ns1(is) = sum(sum(sum(fs1_SP(:, :, :, is), 3), 2), 1)*delv3
            ns1(is) = ns1(is)*fs0val

            us1(1, is) = (0., 0.)
            us1(2, is) = (0., 0.)
            us1(3, is) = (0., 0.)

            ! Fluid Velocity: First Moment of total f = delta f (since int v f_0=0)
            !x-component
            if(useOnlyReferenceWpar) then
               wIs = vtp*sqrt(spec(is)%mu_s/spec(is)%tau_s/spec(is)%alph_s)*sqrt(spec(is)%mu_s/spec(is)%tau_s)**(-1.5)
            else
               wIs = vtp*sqrt(1./spec(is)%alph_s)
            endif
            do ivx = ivxmin, ivxmax
               us1(1, is) = us1(1, is) + vvx(ivx)*sum(sum(fs1_SP(ivx, :, :, is), 2), 1)*delv3
            end do
            us1(1, is) = wIs*(1./wparth**3)*us1(1, is)*fs0val
            !y-component
            do ivy = ivymin, ivymax
               us1(2, is) = us1(2, is) + vvy(ivy)*sum(sum(fs1_SP(:, ivy, :, is), 2), 1)*delv3
            end do
            us1(2, is) = wIs*(1./wparth**3)*us1(2, is)*fs0val
            !z-component
            wIs = vtp*sqrt(spec(is)%mu_s/spec(is)%tau_s)
            if(useOnlyReferenceWpar) then
               wIs = vtp*sqrt(spec(is)%mu_s/spec(is)%tau_s)*sqrt(spec(is)%mu_s/spec(is)%tau_s)**(-1.5)
            else
               wIs = vtp
            endif
            do ivz = ivzmin, ivzmax
               us1(3, is) = us1(3, is) + vvz(ivz)*sum(sum(fs1_SP(:, :, ivz, is), 2), 1)*delv3
            end do
            us1(3, is) = wIs*(1./wparth**3)*us1(3, is)*fs0val

            !Integrate Correlations
            if(useOnlyReferenceWpar) then
               wIs = vtp*sqrt(spec(is)%mu_s/spec(is)%tau_s/spec(is)%alph_s)*sqrt(spec(is)%mu_s/spec(is)%tau_s)**(-1.5)
            else
               wIs = vtp*sqrt(1./spec(is)%alph_s)
            endif
            jxex(is) = sum(sum(sum(corex(:, :, :, is), 3), 2), 1)*delv3 !int_v CEx= jxEx
            jxex(is) = wIs*jxex(is)*(1./wparth**3)*fs0val
            jyey(is) = sum(sum(sum(corey(:, :, :, is), 3), 2), 1)*delv3 !int_v CEy= jyEy
            jyey(is) = wIs*jyey(is)*(1./wparth**3)*fs0val
            if(useOnlyReferenceWpar) then
               wIs = vtp*sqrt(spec(is)%mu_s/spec(is)%tau_s)*sqrt(spec(is)%mu_s/spec(is)%tau_s)**(-1.5)
            else
               wIs = vtp
            endif
            jzez(is) = sum(sum(sum(corez(:, :, :, is), 3), 2), 1)*delv3 !int_v CEz= jzEz
            jzez(is) = wIs*jzez(is)*(1./wparth**3)*fs0val
         end do
         !=============================================================================
         ! END Integrate Distribution and Correlations over velocity
         !=============================================================================
      end if

      !=============================================================================
      ! Output Distributions and Correlations to Files
      !=============================================================================
      if(1==1) then !write 3d f1 for detailed calcs in post like degenerate entropy modes
         do is = 1, nspec
            !make file to store result
            unit_s = 12 + 5*is !note: unit = 5,6 are reserved by standard fortran for input form keyboard/ writing to screen
            write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
                 '.dfs3D.real.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
            open (unit=unit_s, file=trim(filename), status='replace')

            write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
                 '.dfs3D.imag.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
            open (unit=unit_s + 1, file=trim(filename), status='replace')

            do jj = 0, 1
               write (unit_s + jj, '(8a22)') 'tau', 'bi', 'kpar', 'kperp', 'vti', 'mu', 'omega.r', 'omega.i'
               write (unit_s + jj, '(8es22.7)') spec(is)%tau_s, betap, kpar, kperp, vtp, spec(is)%mu_s, &
                  real(omega*sqrt(betap)/kpar), aimag(omega*sqrt(betap)/kpar)
               write (unit_s + jj, '(7a22)') 'vxmin', 'vxmax', 'vymin', 'vymax', 'vzmin', 'vzmax', 'delv'
               write (unit_s + jj, '(7es22.7)') vxmin, vxmax, vymin, vymax, vzmin, vzmax, delv
               write (unit_s + jj, *) '-------------'
            end do

            ! fs1(vx,vy,vz) --------------------------------------------------------------
            do ivx = ivxmin, ivxmax
               do ivy = ivymin, ivymax
                  do ivz = ivzmin, ivzmax
                     if (ABS(real(fs1(ivx, ivy, ivz, is))) .lt. 9.999E-99) then
                        write (unit_s, '(2es17.5)', advance='no') 0.
                     else if (ABS(real(fs1(ivx, ivy, ivz, is))) .gt. 9.999E+99) then
                        write (unit_s, '(2es17.5)', advance='no') 9.999E+99
                     else
                        write (unit_s, '(2es17.5)', advance='no') real(fs1(ivx, ivy, ivz, is))
                     end if

                     if (ABS(aimag(fs1(ivx, ivy, ivz, is))) .lt. 9.999E-99) then
                        write (unit_s + 1, '(2es17.5)', advance='no') 0.
                     else if (ABS(aimag(fs1(ivx, ivy, ivz, is))) .gt. 9.999E+99) then
                        write (unit_s + 1, '(2es17.5)', advance='no') 9.999E+99
                     else
                        write (unit_s + 1, '(2es17.5)', advance='no') aimag(fs1(ivx, ivy, ivz, is))
                     end if
                  end do

                  ! end a line for this (ivx, ivy) slice
                  write (unit_s, *)
                  write (unit_s + 1, *)
               end do

               ! keep your original row-separators across all units
               write (unit_s,     *)
               write (unit_s + 1, *)
            end do
            write (unit_s, *) '---'
            write (unit_s + 1, *) '---'

         end do
      endif


      do is = 1, nspec
         call check_nbesmax(MAX(ABS(vxmin), ABS(vxmax), ABS(vymin), ABS(vymax), ABS(vzmin), ABS(vzmax)), &
                            spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s)

         !make file to store result
         unit_s = 12 + 5*is !note: unit = 5,6 are reserved by standard fortran for input form keyboard/ writing to screen
         write (filename, '(5A,I0.2,1A,I0.2)') &
              'data/', trim(dataName), '/', trim(outputName), '.cparcart.specie', (is), '.mode', &
              wrootindex !Assumes nspec,nroots < 100 for filename formating (cart is for cartesian)
         open (unit=unit_s, file=trim(filename), status='replace')

         write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
              '.cperp1.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 1, file=trim(filename), status='replace')

         write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
              '.cperp2.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 2, file=trim(filename), status='replace')

         write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
              '.dfs.real.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 3, file=trim(filename), status='replace')

         write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
              '.dfs.imag.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 4, file=trim(filename), status='replace')

         write (*, *) 'Writing fpc for species ', is
         write (*, *) 'Writing omega/kpar V_a normalization to file...'

         !Write header information to output all 4 files
         do jj = 0, 4
            write (unit_s + jj, '(8a22)') 'tau', 'bi', 'kpar', 'kperp', 'vti', 'mu', 'omega.r', 'omega.i'
            write (unit_s + jj, '(8es22.7)') spec(is)%tau_s, betap, kpar, kperp, vtp, spec(is)%mu_s, &
               real(omega*sqrt(betap)/kpar), aimag(omega*sqrt(betap)/kpar)
            write (unit_s + jj, '(7a22)') 'vxmin', 'vxmax', 'vymin', 'vymax', 'vzmin', 'vzmax', 'delv'
            write (unit_s + jj, '(7es22.7)') vxmin, vxmax, vymin, vymax, vzmin, vzmax, delv
            write (unit_s + jj, *) '-------------'
         end do

         !CEi(vx,vy)--------------------------------------------------------------
         do ivx = ivxmin, ivxmax
            do ivy = ivymin, ivymax
               if (ABS(corez_xy(ivx, ivy, is)) .lt. 9.999E-99) then
                  write (unit_s, '(es17.5)', advance='no') 0.
               else if (ABS(corez_xy(ivx, ivy, is)) .gt. 9.999E+99) then
                  write (unit_s, '(es17.5)', advance='no') 9.999E+99
               else
                  write (unit_s, '(es17.5)', advance='no') corez_xy(ivx, ivy, is)
               end if

               if (ABS(corex_xy(ivx, ivy, is)) .lt. 9.999E-99) then
                  write (unit_s + 1, '(es17.5)', advance='no') 0.
               else if (ABS(corex_xy(ivx, ivy, is)) .gt. 9.999E+99) then
                  write (unit_s + 1, '(es17.5)', advance='no') 9.999E+99
               else
                  write (unit_s + 1, '(es17.5)', advance='no') corex_xy(ivx, ivy, is)
               end if

               if (ABS(corey_xy(ivx, ivy, is)) .lt. 9.999E-99) then
                  write (unit_s + 2, '(es17.5)', advance='no') 0.
               else if (ABS(corey_xy(ivx, ivy, is)) .gt. 9.999E+99) then
                  write (unit_s + 2, '(es17.5)', advance='no') 9.999E+99
               else
                  write (unit_s + 2, '(es17.5)', advance='no') corey_xy(ivx, ivy, is)
               end if

               if (ABS(real(fs1_xy(ivx, ivy, is))) .lt. 9.999E-99) then
                  write (unit_s + 3, '(2es17.5)', advance='no') 0.
               else if (ABS(real(fs1_xy(ivx, ivy, is))) .gt. 9.999E+99) then
                  write (unit_s + 3, '(2es17.5)', advance='no') 9.999E+99
               else
                  write (unit_s + 3, '(2es17.5)', advance='no') real(fs1_xy(ivx, ivy, is))
               end if

               if (ABS(aimag(fs1_xy(ivx, ivy, is))) .lt. 9.999E-99) then
                  write (unit_s + 4, '(2es17.5)', advance='no') 0.
               else if (ABS(aimag(fs1_xy(ivx, ivy, is))) .gt. 9.999E+99) then
                  write (unit_s + 4, '(2es17.5)', advance='no') 9.999E+99
               else
                  write (unit_s + 4, '(2es17.5)', advance='no') aimag(fs1_xy(ivx, ivy, is))
               end if
            end do
            write (unit_s, *)
            write (unit_s + 1, *)
            write (unit_s + 2, *)
            write (unit_s + 3, *)
            write (unit_s + 4, *)
         end do
         write (unit_s, *) '---'
         write (unit_s + 1, *) '---'
         write (unit_s + 2, *) '---'
         write (unit_s + 3, *) '---'
         write (unit_s + 4, *) '---'

         !CEi(vx,vz)--------------------------------------------------------------
         do ivx = ivxmin, ivxmax
            do ivz = ivzmin, ivzmax
               if (ABS(corez_xz(ivx, ivz, is)) .lt. 9.999E-99) then
                  write (unit_s, '(es17.5)', advance='no') 0.
               else
                  write (unit_s, '(es17.5)', advance='no') corez_xz(ivx, ivz, is)
               end if
               if (ABS(corex_xz(ivx, ivz, is)) .lt. 9.999E-99) then
                  write (unit_s + 1, '(es17.5)', advance='no') 0.
               else
                  write (unit_s + 1, '(es17.5)', advance='no') corex_xz(ivx, ivz, is)
               end if
               if (ABS(corey_xz(ivx, ivz, is)) .lt. 9.999E-99) then
                  write (unit_s + 2, '(es17.5)', advance='no') 0.
               else
                  write (unit_s + 2, '(es17.5)', advance='no') corey_xz(ivx, ivz, is)
               end if
               if (ABS(real(fs1_xz(ivx, ivz, is))) .lt. 9.999E-99) then
                  write (unit_s + 3, '(2es17.5)', advance='no') 0.
               else
                  write (unit_s + 3, '(2es17.5)', advance='no') real(fs1_xz(ivx, ivz, is))
               end if
               if (ABS(aimag(fs1_xz(ivx, ivz, is))) .lt. 9.999E-99) then
                  write (unit_s + 4, '(2es17.5)', advance='no') 0.
               else
                  write (unit_s + 4, '(2es17.5)', advance='no') aimag(fs1_xz(ivx, ivz, is))
               end if
            end do
            write (unit_s, *)
            write (unit_s + 1, *)
            write (unit_s + 2, *)
            write (unit_s + 3, *)
            write (unit_s + 4, *)
         end do
         write (unit_s, *) '---'
         write (unit_s + 1, *) '---'
         write (unit_s + 2, *) '---'
         write (unit_s + 3, *) '---'
         write (unit_s + 4, *) '---'

         !CEi(vy,vz)-------------------------------------------------------------
         do ivz = ivzmin, ivzmax
            do ivy = ivymin, ivymax
               if (ABS(corez_zy(ivz, ivy, is)) .lt. 9.999E-99) then
                  write (unit_s, '(es17.5)', advance='no') 0.
               else
                  write (unit_s, '(es17.5)', advance='no') corez_zy(ivz, ivy, is)
               end if
               if (ABS(corex_zy(ivz, ivy, is)) .lt. 9.999E-99) then
                  write (unit_s + 1, '(es17.5)', advance='no') 0.
               else
                  write (unit_s + 1, '(es17.5)', advance='no') corex_zy(ivz, ivy, is)
               end if
               if (ABS(corey_zy(ivz, ivy, is)) .lt. 9.999E-99) then
                  write (unit_s + 2, '(es17.5)', advance='no') 0.
               else
                  write (unit_s + 2, '(es17.5)', advance='no') corey_zy(ivz, ivy, is)
               end if
               if (ABS(real(fs1_zy(ivz, ivy, is))) .lt. 9.999E-99) then
                  write (unit_s + 3, '(2es17.5)', advance='no') 0.
               else
                  write (unit_s + 3, '(2es17.5)', advance='no') real(fs1_zy(ivz, ivy, is))
               end if
               if (ABS(aimag(fs1_zy(ivz, ivy, is))) .lt. 9.999E-99) then
                  write (unit_s + 4, '(2es17.5)', advance='no') 0.
               else
                  write (unit_s + 4, '(2es17.5)', advance='no') aimag(fs1_zy(ivz, ivy, is))
               end if
            end do
            write (unit_s, *)
            write (unit_s + 1, *)
            write (unit_s + 2, *)
            write (unit_s + 3, *)
            write (unit_s + 4, *)
         end do
         write (unit_s, *) '---'
         write (unit_s + 1, *) '---'
         write (unit_s + 2, *) '---'
         write (unit_s + 3, *) '---'
         write (unit_s + 4, *) '---'
      end do

      close (unit_s)
      close (unit_s + 1)
      close (unit_s + 2)
      close (unit_s + 3)
      close (unit_s + 4)

      if (computemoment) then
         !Write Complex Eigenfunction-------------------------------------------
         !The below output is for debugging and is not intended to be used by end users...
         write (filename, '(5A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
              '.eigen.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 5, file=trim(filename), status='replace')

         !Do some write formatting
         !If really small (less than 10^-99 in magnitude)- round down to zero for formatting
         if (ABS(bf(1)) .lt. 9.999E-99) then
            bf(1) = 0.
         end if
         if (ABS(bf(2)) .lt. 9.999E-99) then
            bf(2) = 0.
         end if
         if (ABS(bf(3)) .lt. 9.999E-99) then
            bf(3) = 0.
         end if
         if (ABS(ef(1)) .lt. 9.999E-99) then
            ef(1) = 0.
         end if
         if (ABS(ef(2)) .lt. 9.999E-99) then
            ef(2) = 0.
         end if
         if (ABS(ef(3)) .lt. 9.999E-99) then
            ef(3) = 0.
         end if
         do is = 1, nspec
            if (ABS(Us(1, is)) .lt. 9.999E-99) then
               Us(1, is) = 0.
            end if
            if (ABS(Us(2, is)) .lt. 9.999E-99) then
               Us(2, is) = 0.
            end if
            if (ABS(Us(3, is)) .lt. 9.999E-99) then
               Us(3, is) = 0.
            end if
            if (ABS(ns(is)) .lt. 9.999E-99) then
               ns(is) = 0.
            end if
            if (ABS(Ps(is)) .lt. 9.999E-99) then
               Ps(is) = 0.
            end if
            if (ABS(Ps_split(1,is)) .lt. 9.999E-99) then
               Ps_split(1,is) = 0.
            end if
            if (ABS(Ps_split(2,is)) .lt. 9.999E-99) then
               Ps_split(2,is) = 0.
            end if
            if (ABS(Ps_split(3,is)) .lt. 9.999E-99) then
               Ps_split(3,is) = 0.
            end if
            if (ABS(Ps_split(4,is)) .lt. 9.999E-99) then
               Ps_split(4,is) = 0.
            end if
            if (ABS(Ps_split(5,is)) .lt. 9.999E-99) then
               Ps_split(5,is) = 0.
            end if
            if (ABS(Ps_split(6,is)) .lt. 9.999E-99) then
               Ps_split(6,is) = 0.
            endif
            if (ABS(Ps_split(7,is)) .lt. 9.999E-99) then
               Ps_split(7,is) = 0.
            end if
         end do

         !Write format (consistent with usual PLUME output)
         write (fmt, '(a,i0,a)') '(6es15.6,12es15.6,', 16*nspec, 'es15.6)'
         write (unit_s + 5, fmt) &
            kperp, kpar, betap, vtp, &
            omega, &
            bf(1:3), ef(1:3), Us(1:3, 1:nspec), ns(1:nspec), &
            Ps(1:nspec), Ps_split(1:7, 1:nspec)
         close (unit_s + 5)

         !Write Velocity Integrated Moments-------------------------------------------
         !The below output is for debugging and is not intended to be used by end users...
         write (filename, '(5A,I0.2)') 'data/', trim(dataName), '/', trim(outputName),&
         '.mom.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 5, file=trim(filename), status='replace')

         !Do some write formatting
         !If really small (less than 10^-99 in magnitude)- round down to zero for formatting
         do is = 1, nspec
            if (ABS(ns1(is)) .lt. 9.999E-99) then
               ns1(is) = 0.
            end if
            if (ABS(us1(1, is)) .lt. 9.999E-99) then
               us1(1, is) = 0.
            end if
            if (ABS(us1(2, is)) .lt. 9.999E-99) then
               us1(2, is) = 0.
            end if
            if (ABS(us1(3, is)) .lt. 9.999E-99) then
               us1(3, is) = 0.
            end if
            if (ABS(jxex(is)) .lt. 9.999E-99) then
               jxex(is) = 0.
            end if
            if (ABS(jyey(is)) .lt. 9.999E-99) then
               jyey(is) = 0.
            end if
            if (ABS(jzez(is)) .lt. 9.999E-99) then
               jzez(is) = 0.
            end if
         end do

         write (fmt, '(a,i0,a)') '(', 11*nspec, 'es15.6)'
         write (unit_s + 5, fmt) &
            ns1(1:nspec), us1(:, 1:nspec), jxex(1:nspec), jyey(1:nspec), jzez(1:nspec)
         close (unit_s + 5)

      end if
      !=============================================================================
      ! END Output Distributions and Correlations to Files
      !=============================================================================

      !Deallocate variables
      deallocate (corex_xy, corex_xz, corex_zy)
      deallocate (corey_xy, corey_xz, corey_zy)
      deallocate (corez_xy, corez_xz, corez_zy)
      deallocate (corex, corey, corez)
      deallocate (dfs1dvx, dfs1dvy, dfs1dvz)
      deallocate (fs0, fs1)
      if (computemoment) then
         deallocate (fs1_SP)
         deallocate (ns1, us1)
         deallocate (jxex, jyey, jzez)
      end if
      deallocate (hatV_s)
      deallocate (vvx, vvy, vvz)

   end subroutine compute_fpc_cart

   !------------------------------------------------------------------------------
   !                           Collin Brown, 2020
   !------------------------------------------------------------------------------
   subroutine compute_fpc_gyro(wrootindex)
      !! Computes the FPC associated with the linear fs1 and eigenfunction
      !! response on a square cartesian grid and writes fs1 and FPC to file

      use vars, only: betap=>solver_betap, kperp=>solver_kperp, kpar=>solver_kpar
      use vars, only: vtp=>solver_vtp, nspec, spec=>solver_spec
      use vars, only: vperpmin, vperpmax, vparmin, vparmax, delv, nbesmax
      use vars, only: elecdircontribution
      use vars, only: wroots, nroots
      use vars, only: outputName, dataName
      use vars, only: computemoment

      use vars, only: has_cold_species
      use disprels, only: calc_eigen, rtsec, disp

      integer, intent(in) :: wrootindex
      !! index of selected root

      character(path_buffer) :: filename
      !! Output File name

      character(path_buffer) :: outputPath
      !! Output folder

      character(path_buffer) :: cmd
      !! Varaible to store command line commands

      real    :: vperpi, vpari
      !! normalized velocity space current value in loop

      integer :: vperpindex, vparindex
      !! loop counters

      complex :: omega
      !! Complex Frequency

      real    :: Cor_par_s, Cor_perp_s
      !! normalized correlation value

      real    :: wi, gi
      !! Freq and Damping of initial guess

      complex :: ominit
      !! Complex Frequency initial guess

      complex :: om1, om2
      !! Bracket Values

      integer :: iflag
      !! Flag for Root search

      real, parameter :: tol = 1.0E-13
      !! Root Search Tolerance

      real, parameter :: prec = 1.E-7
      !! Root Finding precision

      integer :: numstepvperp, numstepvpar
      !! total number of steps in loop

      logical :: ex
      !! used to check if results directory exists

      integer :: status
      !! used to check return status of if directory exists

      complex, dimension(1:3)       :: ef, bf
      !! E, B

      complex, dimension(1:nspec)     :: ns
      !! density eigenmode

      complex, dimension(1:3, 1:nspec) :: Us
      !! Velocity eigenmode

      !Heating (Required parameters of calc eigen) ----------
      real, dimension(1:nspec) :: Ps
      !! Power into/out of species

      !real, dimension(1:4, 1:nspec) :: Ps_split
      !! Power into/out of species
      !! Deprecated

      real, dimension(1:7, 1:nspec) :: Ps_split
      !! Power into/out of species (includes all diagonal terms added by GGH in 2023)

      real :: Ew
      !! wave energy

      !loop counter/ loop parameters -------

      integer :: is
      !! species counter

      integer :: unit_s
      !! out file unit counter

      character(100)  :: fmt
      !! Eigenfunction Output Format

      real :: start, finish
      !! debug/test to measure runtime of function

      real, allocatable, dimension(:) :: vvperp, vvpar, vvphi
      !! Velocity grid values (norm: w_par_s)

      integer :: ivperp, ivpar, ivphi
      !! Index for each velocity dimension

      integer :: ivperpmin, ivperpmax, ivparmin, ivparmax, ivphimin, ivphimax
      !! Index limits

      real :: vvperp1temp, vvperp2temp
      !! Temporary velocity space coordinate variable

      real, allocatable, dimension(:, :, :, :) :: fs0
      !! Dimensionless equilibrium fs0

      complex, allocatable, dimension(:, :, :, :) :: fs1
      !! Perturbed Dist for all species

      real :: fs0_temp
      !! Temporary Dimensionless equilibrium fs0 at adjacent location of fs0 array
      !! in vperp1/vperp2 direction (used for derivatives)

      complex, allocatable, dimension(:, :, :, :) :: fs1_plus_delvperp1, fs1_plus_delvperp2
      complex, allocatable, dimension(:, :, :, :) :: fs1_minus_delvperp1, fs1_minus_delvperp2
      !! perturbed dist at adjacent location of fs0 array in vperp1/vperp2 direction
      !! (used for derivatives) !Perturbed Dist for all species

      real :: phi_adjacent
      !! var used to compute fs0/fs1 at adjacent location in vperp1/vperp2 direction

      real :: vperp_adjacent, vperp1_adjacent, vperp2_adjacent
      !! vars used to compute fs0/fs1 at adjacent location in vperp1/vperp2 direction

      real, allocatable, dimension(:)  :: hatV_s
      !! Flow normalized to wpar_s

      complex, allocatable, dimension(:, :, :, :) :: dfs1dvpar, dfs1dvperp1, dfs1dvperp2
      !! derivative of fs1 on the 3d grid for each species

      real, allocatable, dimension(:, :, :, :) :: corepar, coreperp
      !! 3V Correlations (in cylindrical coords)

      real, allocatable, dimension(:, :, :) :: corepar_cyln, coreperp_cyln
      !! 2V Corrs

      complex, allocatable, dimension(:, :, :) :: fs1_cyln
      !! 2V fs1

      integer :: jj
      !! Index

      real :: delv3
      !! delv^3

      real :: pi
      !! 3.14159...

      real :: eeuler
      !! eulers number

      complex    :: exbar
      !! amplitude factor of fs1 which is \propto Ex/B0 (B0 is external B)

      if (has_cold_species()) error stop 'ERROR: cold-fluid FPC diagnostics are unavailable in Stage 2.'

      exbar = (1.0, 0.) !assume a default value...

      pi = 4.0*ATAN(1.0)
      eeuler = EXP(1.0)

      if (computemoment) then
         !It would be computationally intense and not needed as our goal is simply to verify calc_fs1, which can be done using the cartesian case
         call emit_warning( &
              ' '//"WARNING! The gyro routine does not support computing moments at this time due to computational demand!")
      end if

      ! Check if the "data" directory exists
      status = system('test -d data')
      if (status == 0) then
         write (*, *) "Assuming data folder already exists..."
      else
         write (*, *) "Creating data folder for output..."
         CALL system('mkdir data')
         write (*, *) "Saving output to data folder..."
      end if

      ! Check if the subfolder "dataName" exists inside "data"
      write (outputPath, *) 'data/', trim(dataName)

      status = system('test -d ' // trim(outputPath))
      if (status == 0) then
         write (*, *) "Assuming subfolder ", trim(dataName), " already exists"
      else
         write (*, *) "Creating data subfolder ", trim(dataName)
         CALL system('mkdir ' // trim(outputPath))  ! Create the subfolder
         write (*, *) "Saving to data subfolder ", trim(dataName)
      end if



      !Grab dispersion relation solution
      wi = wroots(1, wrootindex)
      gi = wroots(2, wrootindex)
      ominit = cmplx(wi, gi)
      om1 = ominit*(1.-prec)
      om2 = ominit*(1.+prec)

      ! Refine Omega Value
      iflag = 0
      omega = rtsec(disp, om1, om2, tol, iflag)
      omega = ominit

      call calc_eigen(omega, ef, bf, Us, ns, Ps, Ps_split, .true., .true.)

      if (ABS(aimag(omega)) .gt. 1./eeuler) then
         call emit_warning(' '//'WARNING: damping term of omega is stronger than 1/eeuler- the assumptions made to derive the FPC ')
         call emit_warning(' '//'(see appendix B of Brown et al 2025) might be significantly incorrect ')
         call emit_warning(' '//'(although this cutoff is somewhat arbitrary)!')
      end if

      !==============================================================================
      ! Create Velocity grid and allocate variables
      !==============================================================================
      ! Create velocity grid variables: vvx,vvy,vvz
      ! NOTE: All (x,y,z) velocity values are normalized to species parallel thermal velocity
      ! NOTE: Code below assumes max.min values are integer multiples of delv (if not, throw warning flag!)
      ivparmin = int(vparmin/delv)
      if (real(ivparmin) .ne. vparmin/delv) then
         call emit_warning(' '//'WARNING: vparmin not integer multiple of delv')
      end if
      ivparmax = int(vparmax/delv)
      if (real(ivparmax) .ne. vparmax/delv) then
         call emit_warning(' '//'WARNING: vparmax not integer multiple of delv')
      end if
      ivperpmin = int(vperpmin/delv)
      if (real(ivperpmin) .ne. vperpmin/delv) then
         call emit_warning(' '//'WARNING: vperpmin not integer multiple of delv')
      end if
      ivperpmax = int(vperpmax/delv)
      if (real(ivperpmax) .ne. vperpmax/delv) then
         call emit_warning(' '//'WARNING: vperpmax not integer multiple of delv')
      end if
      ivphimin = 0
      ivphimax = 30

      !Allocate velocity grid variables
      allocate (vvperp(ivperpmin:ivperpmax)); vvperp(:) = 0.
      allocate (vvpar(ivparmin:ivparmax)); vvpar(:) = 0.
      allocate (vvphi(ivphimin:ivphimax)); vvphi(:) = 0.
      !Populate velocity grid values
      do ivperp = ivperpmin, ivperpmax
         vvperp(ivperp) = real(ivperp)*delv
      end do
      do ivpar = ivparmin, ivparmax
         vvpar(ivpar) = real(ivpar)*delv
      end do
      do ivphi = ivphimin, ivphimax
         vvphi(ivphi) = real(ivphi)*2*pi/ivphimax
      end do

      !Allocate fs1 and fs0 variables
      allocate (fs0(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      fs0(:, :, :, :) = 0.
      allocate (fs1(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      fs1(:, :, :, :) = 0.
      allocate (fs1_plus_delvperp1(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      fs1_plus_delvperp1(:, :, :, :) = 0.
      allocate (fs1_minus_delvperp1(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      fs1_minus_delvperp1(:, :, :, :) = 0.
      allocate (fs1_plus_delvperp2(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      fs1_plus_delvperp2(:, :, :, :) = 0.
      allocate (fs1_minus_delvperp2(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      fs1_minus_delvperp2(:, :, :, :) = 0.

      !Allocate Bessel function values
      allocate (jbess(-nbesmax - 1:nbesmax + 1)); jbess(:) = 0.
      !=============================================================================
      ! END Create Velocity grid and allocate variables
      !=============================================================================

      !=============================================================================
      ! Calculate fs0 and fs1 on (vperp,vpar,vphi) grid
      !=============================================================================
      allocate (hatV_s(nspec))

      !Loop over (vperp,vpar,vphi) grid and compute fs0 and fs1
      do is = 1, nspec
         call check_nbesmax(MAX(ABS(vparmin), ABS(vparmax), ABS(vperpmin), ABS(vperpmax)), &
              spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s)

         !Create variable for parallel flow velocity normalized to
         !       species parallel thermal speed
         hatV_s(is) = spec(is)%vv_s*sqrt(spec(is)%tau_s/(spec(is)%mu_s*betap))
         do ivperp = ivperpmin, ivperpmax
            do ivpar = ivparmin, ivparmax
               do ivphi = ivphimin, ivphimax
                  !Compute dimensionless equilibrium Distribution value, fs0
                  fs0(ivperp, ivpar, ivphi, is) = fs0hat(vvperp(ivperp), vvpar(ivpar), hatV_s(is), spec(is)%alph_s)
                  !Compute perturbed  Distribution value, fs1
                  call calc_fs1(omega, vvperp(ivperp), vvpar(ivpar), vvphi(ivphi), ef, bf, hatV_s(is),&
                       spec(is)%q_s, spec(is)%alph_s, &
                       spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s, &
                       elecdircontribution, exbar, fs0(ivperp, ivpar, ivphi, is), fs1(ivperp, ivpar, ivphi, is), 0.,spec(is)%nu_ns)

                  !compute fs1 at adjacent locations in vperp1/vperp2 direction to take derivatives with later
                  !Note: delv may not be the best choice here when it is large.
                  !Consider using a separate variable to determine locations that we approximate derivative at
                  vperp1_adjacent = vvperp(ivperp)*COS(vvphi(ivphi)) + delv
                  vperp2_adjacent = vvperp(ivperp)*SIN(vvphi(ivphi))
                  phi_adjacent = ATAN2(vperp2_adjacent, vperp1_adjacent)
                  vperp_adjacent = SQRT(vperp1_adjacent**2 + vperp2_adjacent**2)
                  fs0_temp = fs0hat(vperp_adjacent, vvpar(ivpar), hatV_s(is), spec(is)%alph_s)
                  call calc_fs1(omega, vperp_adjacent, vvpar(ivpar), phi_adjacent, ef, bf, &
                       hatV_s(is), spec(is)%q_s, spec(is)%alph_s, &
                       spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s, elecdircontribution, &
                       exbar, fs0_temp, fs1_plus_delvperp1(ivperp, ivpar, ivphi, is), 0.,spec(is)%nu_ns)
                  vperp1_adjacent = vvperp(ivperp)*COS(vvphi(ivphi)) - delv
                  vperp2_adjacent = vvperp(ivperp)*SIN(vvphi(ivphi))
                  phi_adjacent = ATAN2(vperp2_adjacent, vperp1_adjacent)
                  vperp_adjacent = SQRT(vperp1_adjacent**2 + vperp2_adjacent**2)
                  fs0_temp = fs0hat(vperp_adjacent, vvpar(ivpar), hatV_s(is), spec(is)%alph_s)
                  call calc_fs1(omega, vperp_adjacent, vvpar(ivpar), phi_adjacent, ef, bf, &
                       hatV_s(is), spec(is)%q_s, spec(is)%alph_s, &
                       spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s, elecdircontribution, &
                       exbar, fs0_temp, fs1_minus_delvperp1(ivperp, ivpar, ivphi, is), 0.,spec(is)%nu_ns)
                  vperp1_adjacent = vvperp(ivperp)*COS(vvphi(ivphi))
                  vperp2_adjacent = vvperp(ivperp)*SIN(vvphi(ivphi)) + delv
                  phi_adjacent = ATAN2(vperp2_adjacent, vperp1_adjacent)
                  vperp_adjacent = SQRT(vperp1_adjacent**2 + vperp2_adjacent**2)
                  fs0_temp = fs0hat(vperp_adjacent, vvpar(ivpar), hatV_s(is), spec(is)%alph_s)
                  call calc_fs1(omega, vperp_adjacent, vvpar(ivpar), phi_adjacent, ef, bf, &
                       hatV_s(is), spec(is)%q_s, spec(is)%alph_s, &
                       spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s, elecdircontribution, &
                       exbar, fs0_temp, fs1_plus_delvperp2(ivperp, ivpar, ivphi, is), 0.,spec(is)%nu_ns)
                  vperp1_adjacent = vvperp(ivperp)*COS(vvphi(ivphi))
                  vperp2_adjacent = vvperp(ivperp)*SIN(vvphi(ivphi)) - delv
                  phi_adjacent = ATAN2(vperp2_adjacent, vperp1_adjacent)
                  vperp_adjacent = SQRT(vperp1_adjacent**2 + vperp2_adjacent**2)
                  fs0_temp = fs0hat(vperp_adjacent, vvpar(ivpar), hatV_s(is), spec(is)%alph_s)
                  call calc_fs1(omega, vperp_adjacent, vvpar(ivpar), phi_adjacent, ef, bf, &
                       hatV_s(is), spec(is)%q_s, spec(is)%alph_s, &
                       spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s, elecdircontribution, &
                       exbar, fs0_temp, fs1_minus_delvperp2(ivperp, ivpar, ivphi, is), 0.,spec(is)%nu_ns)
               end do
            end do
         end do
      end do
      !=============================================================================
      ! End Calculate fs0 and fs1 on (vx,vy,vz) grid
      !=============================================================================

      !=============================================================================
      ! Calculate velocity derivatives of fs1
      !=============================================================================
      allocate (dfs1dvperp1(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      dfs1dvperp1 = 0.
      allocate (dfs1dvperp2(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      dfs1dvperp2 = 0.
      allocate (dfs1dvpar(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec))
      dfs1dvpar = 0.

      do is = 1, nspec
         !dfs1/dvpar-------------------------------------------------------
         do ivperp = ivperpmin, ivperpmax
            do ivphi = ivphimin, ivphimax
               !First point: 1st order Finite difference
               dfs1dvpar(ivperp, ivpar, ivphi, is) = &
                  (fs1(ivperp, ivpar + 1, ivphi, is) - fs1(ivperp, ivpar, ivphi, is))/(vvpar(ivparmin + 1) - vvpar(ivparmin)); 
               !Loop: 2nd order Centered Finite difference
               do ivpar = ivparmin + 1, ivparmax - 1
                  dfs1dvpar(ivperp, ivpar, ivphi, is) = &
                     (fs1(ivperp, ivpar + 1, ivphi, is) - fs1(ivperp, ivpar - 1, ivphi, is))/(vvpar(ivpar + 1) - vvpar(ivpar - 1)); 
               end do
               !Last point: 1st order Finite difference
               dfs1dvpar(ivperp, ivpar, ivphi, is) = &
                  (fs1(ivperp, ivpar, ivphi, is) - fs1(ivperp, ivpar - 1, ivphi, is))/(vvpar(ivparmax) - vvpar(ivparmax - 1)); 
            end do
         end do

         !dfs1/dvperp1-------------------------------------------------------
         do ivperp = ivperpmin, ivperpmax
            do ivpar = ivparmin, ivparmax
               do ivphi = ivphimin, ivphimax
                  !Note: this assumes a square grid with even spacings between all points
                  dfs1dvperp1(ivperp, ivpar, ivphi, is) = &
                     (fs1_plus_delvperp1(ivperp, ivpar, ivphi, is) - fs1_minus_delvperp1(ivperp, ivpar, ivphi, is))/(delv); 
               end do
            end do
         end do

         !dfs1/dvperp2-------------------------------------------------------
         do ivperp = ivperpmin, ivperpmax
            do ivpar = ivparmin, ivparmax
               do ivphi = ivphimin, ivphimax
                  !Note: this assumes a square grid with even spacings between all points
                  dfs1dvperp2(ivperp, ivpar, ivphi, is) = &
                     (fs1_plus_delvperp2(ivperp, ivpar, ivphi, is) - fs1_minus_delvperp2(ivperp, ivpar, ivphi, is))/(delv); 
               end do
            end do
         end do
      end do

      !=============================================================================
      ! END Calculate velocity derivatives of fs1
      !=============================================================================

      !=============================================================================
      ! Calculate 3V CEpar, CEperp Correlations
      !=============================================================================
      allocate (coreperp(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec)); coreperp = 0.
      allocate (corepar(ivperpmin:ivperpmax, ivparmin:ivparmax, ivphimin:ivphimax, 1:nspec)); corepar = 0.

      !Loop over (vx,vy,vz) grid and compute CEx, CEy, CEz Correlations
      do is = 1, nspec
         do ivperp = ivperpmin, ivperpmax
            do ivpar = ivparmin, ivparmax
               do ivphi = ivphimin, ivphimax
                  ! CEpar
                  corepar(ivperp, ivpar, ivphi, is) = &
                     -spec(is)%q_s*0.5*vvpar(ivpar)*vvpar(ivpar)*0.5*(CONJG(dfs1dvpar(ivperp, ivpar, ivphi, is))*ef(3) &
                     + dfs1dvpar(ivperp, ivpar, ivphi, is)*CONJG(ef(3)))
                  ! CEperp
                  vvperp1temp = vvperp(ivperp)*COS(vvphi(ivphi))
                  vvperp2temp = vvperp(ivperp)*SIN(vvphi(ivphi))
                  coreperp(ivperp, ivpar, ivphi, is) = &
                     (-spec(is)%q_s*0.5*vvperp1temp*vvperp1temp*(0.5*(CONJG(dfs1dvperp1(ivperp, ivpar, ivphi, is))*ef(1) &
                     + dfs1dvperp1(ivperp, ivpar, ivphi, is)*CONJG(ef(1))))) &
                     - (spec(is)%q_s*0.5*vvperp2temp*vvperp2temp*(0.5*(CONJG(dfs1dvperp2(ivperp, ivpar, ivphi, is))*ef(2) &
                     + dfs1dvperp2(ivperp, ivpar, ivphi, is)*CONJG(ef(2)))))
               end do
            end do
         end do
      end do
      !=============================================================================
      ! END Calculate 3V CEpar, CEperp Correlations
      !=============================================================================

      !=============================================================================
      ! Reduce to 2V fs1 and 2V CEpar, CEperp Correlations
      !=============================================================================
      !Perturbed Distribution------------------------------------------------
      allocate (fs1_cyln(ivperpmin:ivperpmax, ivparmin:ivparmax, 1:nspec)); fs1_cyln = 0.

      !Reduce Distribution
      do is = 1, nspec
         do ivperp = ivperpmin, ivperpmax
            do ivpar = ivparmin, ivparmax
               do ivphi = ivphimin, ivphimax
                  !the cell centered at zero does not have zero radius, this fixes that
                  !(although the way we detect is, is kinda hacky right now! This is fine IFF delv is never really small (less than .001)
                  if(ABS(vvperp(ivperp)) < .001) then
                     fs1_cyln(ivperp, ivpar, is) = &
                        fs1_cyln(ivperp, ivpar, is) + delv/4.*fs1(ivperp, ivpar, ivphi, is)*2*pi/ivphimax
                  else
                     fs1_cyln(ivperp, ivpar, is) = &
                        fs1_cyln(ivperp, ivpar, is) + vvperp(ivperp)*fs1(ivperp, ivpar, ivphi, is)*2*pi/ivphimax
                  endif
               end do
            end do
         end do
      end do

      !Reduce Correlations
      allocate (corepar_cyln(ivperpmin:ivperpmax, ivparmin:ivparmax, 1:nspec)); corepar_cyln = 0.
      allocate (coreperp_cyln(ivperpmin:ivperpmax, ivparmin:ivparmax, 1:nspec)); coreperp_cyln = 0.

      !Reduce Distribution
      do is = 1, nspec
         do ivperp = ivperpmin, ivperpmax
            do ivpar = ivparmin, ivparmax
               do ivphi = ivphimin, ivphimax
                  !the cell centered at zero does not have zero radius, this fixes that
                  !(although the way we detect is, is kinda hacky right now! This is fine IFF delv is never really small (less than .001)
                  if(ABS(vvperp(ivperp)) < .001) then
                     corepar_cyln(ivperp, ivpar, is) = &
                        corepar_cyln(ivperp, ivpar, is) + delv/4.*corepar(ivperp, ivpar, ivphi, is)*2*pi/ivphimax
                  else
                     corepar_cyln(ivperp, ivpar, is) = &
                        corepar_cyln(ivperp, ivpar, is) + vvperp(ivperp)*corepar(ivperp, ivpar, ivphi, is)*2*pi/ivphimax
                  end if
                  if(ABS(vvperp(ivperp)) < .001) then!see above comment
                     coreperp_cyln(ivperp, ivpar, is) = &
                        coreperp_cyln(ivperp, ivpar, is) + delv/4.*coreperp(ivperp, ivpar, ivphi, is)*2*pi/ivphimax
                  else
                     coreperp_cyln(ivperp, ivpar, is) = &
                        coreperp_cyln(ivperp, ivpar, is) + vvperp(ivperp)*coreperp(ivperp, ivpar, ivphi, is)*2*pi/ivphimax
                  endif
               end do
            end do
         end do
      end do
      !=============================================================================
      ! END Reduce to 2V fs1 and 2V CEpar, CEperp Correlations
      !=============================================================================

      !=============================================================================
      ! Output Distributions and Correlations to Files
      !=============================================================================
      do is = 1, nspec
         !make file to store result
         !TODO: used "get unused unit" to get unit_s to pick correct 'number' to write to
         unit_s = 10 + 5*is !note: unit = 5,6 are reserved by standard fortran for input form keyboard/ writing to screen
         write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
              '.cpar.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s, file=trim(filename), status='replace')

         write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
              '.cperp.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 1, file=trim(filename), status='replace')

         write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
            '.df1gyro.real.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 2, file=trim(filename), status='replace')

         write (filename, '(5A,I0.2,1A,I0.2)') 'data/', trim(dataName), '/', trim(outputName), &
            '.df1gyro.imag.specie', (is), '.mode', wrootindex !Assumes nspec,nroots < 100 for filename formating
         open (unit=unit_s + 3, file=trim(filename), status='replace')

         write (*, *) 'Calculating fpc for species ', is
         write (*, *) 'Writing omega/kpar V_a normalization to file...'

         write (unit_s, '(8a22)') 'tau', 'bi', 'kpar', 'kperp', 'vti', 'mu', 'omega.r', 'omega.i'
         write (unit_s, '(8es22.7)') spec(is)%tau_s, betap, kpar, kperp, vtp, spec(is)%mu_s, &
            real(omega*sqrt(betap)/kpar), aimag(omega*sqrt(betap)/kpar)
         write (unit_s, '(5a22)') 'vperpmin', 'vperpmax', 'vparmin', 'vparmax', 'delv'
         write (unit_s, '(5es22.7)') vperpmin, vperpmax, vparmin, vparmax, delv
         write (unit_s, *) '-------------'
         write (unit_s + 1, '(8a22)') 'tau', 'bi', 'kpar', 'kperp', 'vti', 'mu', 'omega.r', 'omega.i'
         write (unit_s + 1, '(8es22.7)') spec(is)%tau_s, betap, kpar, kperp, vtp, spec(is)%mu_s, &
            real(omega*sqrt(betap)/kpar), aimag(omega*sqrt(betap)/kpar)
         write (unit_s + 1, '(5a22)') 'vperpmin', 'vperpmax', 'vparmin', 'vparmax', 'delv'
         write (unit_s + 1, '(5es22.7)') vperpmin, vperpmax, vparmin, vparmax, delv
         write (unit_s + 1, *) '-------------'
         write (unit_s + 2, '(8a22)') 'tau', 'bi', 'kpar', 'kperp', 'vti', 'mu', 'omega.r', 'omega.i'
         write (unit_s + 2, '(8es22.7)') spec(is)%tau_s, betap, kpar, kperp, vtp, spec(is)%mu_s, &
            real(omega*sqrt(betap)/kpar), aimag(omega*sqrt(betap)/kpar)
         write (unit_s + 2, '(5a22)') 'vperpmin', 'vperpmax', 'vparmin', 'vparmax', 'delv'
         write (unit_s + 2, '(5es22.7)') vperpmin, vperpmax, vparmin, vparmax, delv
         write (unit_s + 2, *) '-------------'
         write (unit_s + 3, '(8a22)') 'tau', 'bi', 'kpar', 'kperp', 'vti', 'mu', 'omega.r', 'omega.i'
         write (unit_s + 3, '(8es22.7)') spec(is)%tau_s, betap, kpar, kperp, vtp, spec(is)%mu_s, &
            real(omega*sqrt(betap)/kpar), aimag(omega*sqrt(betap)/kpar)
         write (unit_s + 3, '(5a22)') 'vperpmin', 'vperpmax', 'vparmin', 'vparmax', 'delv'
         write (unit_s + 3, '(5es22.7)') vperpmin, vperpmax, vparmin, vparmax, delv
         write (unit_s + 3, *) '-------------'

         do ivperp = ivperpmin, ivperpmax
            do ivpar = ivparmin, ivparmax
               if (ABS(corepar_cyln(ivperp, ivpar, is)) .lt. 9.999E-99) then
                  write (unit_s, '(es17.5)', advance='no') 0.
               else
                  write (unit_s, '(es17.5)', advance='no') corepar_cyln(ivperp, ivpar, is)
               end if
               if (ABS(coreperp_cyln(ivperp, ivpar, is)) .lt. 9.999E-99) then
                  write (unit_s + 1, '(es17.5)', advance='no') 0.
               else
                  write (unit_s + 1, '(es17.5)', advance='no') coreperp_cyln(ivperp, ivpar, is)
               end if
               if (ABS(real(fs1_cyln(ivperp, ivpar, is))) .lt. 9.999E-99) then
                  write (unit_s + 2, '(es17.5)', advance='no') 0.
               else
                  write (unit_s + 2, '(es17.5)', advance='no') real(fs1_cyln(ivperp, ivpar, is))
               end if
               if (ABS(aimag(fs1_cyln(ivperp, ivpar, is))) .lt. 9.999E-99) then
                  write (unit_s + 3, '(es17.5)', advance='no') 0.
               else
                  write (unit_s + 3, '(es17.5)', advance='no') aimag(fs1_cyln(ivperp, ivpar, is))
               end if
            end do
            write (unit_s, *)
            write (unit_s + 1, *)
            write (unit_s + 2, *)
            write (unit_s + 3, *)
         end do

         close (unit_s)
         close (unit_s + 1)
         close (unit_s + 2)
         close (unit_s + 3)

      end do

      !Deallocate variables
      deallocate (corepar_cyln, coreperp_cyln)
      deallocate (corepar, coreperp)
      deallocate (dfs1dvperp1, dfs1dvperp2, dfs1dvpar)
      deallocate (fs1_plus_delvperp1, fs1_minus_delvperp1, fs1_plus_delvperp2, fs1_minus_delvperp2)
      deallocate (fs0, fs1)
      deallocate (hatV_s)
      deallocate (vvperp, vvpar, vvphi)

   end subroutine compute_fpc_gyro

   !------------------------------------------------------------------------------
   !                           Collin Brown and Greg Howes, 2023
   !------------------------------------------------------------------------------
   real function fs0hat(vperp, vpar, hatV_s, aleph_s)
      !! Determines dimensionless species equilibrium VDF \hat{fs0} at (vperp,vpar)

      !input
      real         :: vperp, vpar
      !! normalized velocity space

      real         :: hatV_s
      !! normalized species drift velocity by wpar_s

      real         :: q_s
      !! normalized species charge

      real         :: aleph_s
      !! T_perp/T_parallel_s

      real         :: tau_s
      !! T_ref/T_s_parallel

      real         :: mu_s
      !! m_ref/m_s

      fs0hat = exp(-1.*(vpar - hatV_s)**2.-(vperp)**2./aleph_s)

   end function fs0hat

   !------------------------------------------------------------------------------
   !                           Collin Brown and Greg Howes, 2025
   !------------------------------------------------------------------------------
   subroutine calc_fs1(omega, vperp, vpar, phi, ef, bf, hatV_s, q_s, aleph_s, tau_s, mu_s, &
        aleph_r, elecdircontribution, exbar, fs0, fs1, epsSokhotski_Plemelj, nu_ns)
      !! Determine species perturbed VDF fs1 at given (vperp,vpar,phi)

      use vars, only: betap=>solver_betap, kperp=>solver_kperp, kpar=>solver_kpar
      use vars, only: vtp=>solver_vtp, pi, delv
      use vars, only: nbesmax
      use bessels, only: bessj_s, bess0_s_prime
      USE nrtype, only: SP, I4B

      complex, intent(in)   :: omega
      !! Complex Frequency

      real, intent(in)      :: vperp, vpar
      !! normalized velocity space

      real, intent(in)      :: phi
      !! azimuthal angle in velocity space

      complex, dimension(1:3), intent(in)   :: ef, bf
      !! E, B eigenfunctions in all 3 directions

      real, intent(in)      :: hatV_s
      !! Drift velocity norm to wpar_s

      real, intent(in)      :: q_s
      !! normalized species charge

      real, intent(in)      :: aleph_s
      !! T_perp/T_parallel_s

      real, intent(in)      :: tau_s
      !! T_ref/T_s|_parallel

      real, intent(in)      :: mu_s
      !! m_ref/m_s

      real, intent(in)      :: aleph_r
      !! T_perp/T_parallel_R

      real, intent(in)      :: elecdircontribution
      !! Sets components of Electric field
      !!(0 (DEFAULT) (or any other value) = Do not modify,
      !!1=Keep only Ex(i.e.Eperp1),
      !!2=Keep only Ey(i.e.Eperp2),
      !!3=Keep only Ez(i.e.Epar))

      complex, intent(in)  :: exbar
      !! normalizaiton factor

      real, intent(in)      :: fs0
      !! normalized zero order distribution

      complex, intent(out)  :: fs1
      !! first order distribution

      real, intent(in) :: epsSokhotski_Plemelj
      !! Small value for Sokhotski_Plemelj when computing moments of fs1; zero when just computing fs1

      real, intent(in) :: nu_ns
      !! Neutral-species collision frequency (using Krook collision operator)

      real             :: epsSokhotski_Plemelj_temp
      !! fixes sign of epsilon

      integer :: n
      !! bessel sum counter

      integer :: m
      !! bessel sum counter

      complex :: ii = (0, 1.)
      !! Imaginary unit: 0+1i

      real :: b_s
      !! Bessel function argument

      !intermediate values (see calculation notes for definitions)
      real :: kpar_temp
      real :: kperp_temp
      complex :: denom
      complex :: emult
      complex :: Wbar_s
      complex :: Ubar_s

      complex :: ef1, ef2, ef3
      complex :: omega_temp
      real :: phi_temp
      real :: vpar_temp
      real :: vperp_temp

      phi_temp = phi

      !Used to 'turn off' contributions by other electric fields...
      if (elecdircontribution == 1.) then
         ef1 = ef(1)
         ef2 = 0.
         ef3 = 0
      else if (elecdircontribution == 2.) then
         ef1 = 0.
         ef2 = ef(2)
         ef3 = 0.
      else if (elecdircontribution == 3.) then
         ef1 = 0.
         ef2 = 0.
         ef3 = ef(3)
      else
         ef1 = ef(1)
         ef2 = ef(2)
         ef3 = ef(3)
      end if

      !fix sign definition difference between swanson/ stix
      !Note, this sign difference causes for a strange mixture of signs in the terms (namely in Ubar_s and Wbar_s) but this has been tested!
      if (q_s .gt. 0.) then
         omega_temp = -real(omega) - ii*aimag(omega) !sign convetion fix
         kpar_temp = -kpar !sign convetion fix
         kperp_temp = kperp !this does not recieve a minus sign due to sign convention;
         !seems to effectively be absorbed by phi but not sure- this is empirically correct tho
         epsSokhotski_Plemelj_temp = -epsSokhotski_Plemelj !sign fix
         !a 'good' eps value depends on the effective grid spacing near the denom.
         !But honestly, its just hard to integrate over a denominator no matter what.
         !Don't expect the best results without tuning eps per generated distribution (but this really only matters when taking moments)
         epsSokhotski_Plemelj_temp = epsSokhotski_Plemelj_temp*&
              kpar_temp*sqrt(mu_s/(tau_s*aleph_r))*delv
         vpar_temp = vpar
         vperp_temp = vperp
         ef3 = ef3
         ef2 = ef2
         ef1 = ef1
      else
         omega_temp = real(omega) - ii*aimag(omega)
         kpar_temp = kpar
         vpar_temp = vpar
         vperp_temp = vperp
         epsSokhotski_Plemelj_temp = epsSokhotski_Plemelj*&
              kpar_temp*sqrt(mu_s/(tau_s*aleph_r))*delv
         ef3 = ef3
         ef2 = ef2
         ef1 = ef1
      end if

      !Compute Bessel functions (if necessary)
      b_s = (kperp_temp*q_s*vperp_temp)/sqrt(mu_s*tau_s*aleph_r)
      if (b_s .ne. bs_last) then
         !Populate jbess with current values
         do n = -nbesmax - 1, nbesmax + 1
            jbess(n) = bessj_s(n, b_s)
         end do
         bs_last = b_s
      end if

      !Double Bessel Sum to calculate fs1=========================================
      fs1 = (0., 0.)
      !Calculate all parts of solution that don't depend on m or n
      Ubar_s = -2.*vperp_temp/aleph_s*(1.+kpar_temp*sqrt(mu_s/(tau_s*aleph_r))/&
           (omega_temp)*((aleph_s - 1)*vpar_temp - aleph_s*hatV_s))

      do n = -nbesmax, nbesmax
         !Calculate all parts of solution that dosn't depend on m
         !epsSokhotski_Plemelj is typically 0 unless using Sokhotski-Plemelj theorem to take moment over this singularity
         denom = (omega_temp - kpar_temp*vpar_temp*sqrt(mu_s/(tau_s*aleph_r)) - &
              n*mu_s/q_s + (0., 1.) * nu_ns) + (0., 1.)*epsSokhotski_Plemelj_temp
         Wbar_s = 2.*(n*mu_s/(q_s*(omega_temp)) - 1.)*(vpar_temp - hatV_s) - &
              2.*(n*mu_s/(q_s*(omega_temp)*aleph_s))*vpar_temp
         emult = (0., 0.)
        
         !Compute emult = n*jbess(n)*Ubar_s/(b_s)*ef1 with identity if needed to avoid div by small or zero
         if (ABS(b_s) < 1.0e-8) then ! Handle small b_s limit (use small-b expansion)
            if (n == 0) then
               emult = 0.
            else
               emult = 0.5 * (jbess(n-1) + jbess(n+1)) * Ubar_s * ef1
            end if
         else
            emult = (n * jbess(n) / b_s) * Ubar_s * ef1
         end if

         if (n .ne. 0) then
            emult = emult + ii*0.5*(jbess(n - 1) - jbess(n + 1))*Ubar_s*ef2
         else
            emult = emult + ii*bess0_s_prime(b_s)*Ubar_s*ef2
         end if
         emult = emult + jbess(n)*Wbar_s*ef3

         do m = -nbesmax, nbesmax
            fs1 = fs1 + jbess(m)*exp(ii*(m - n)*phi_temp)*emult/denom
         end do
      end do
      fs1 = -1.*ii*sqrt(mu_s*tau_s/betap)*(exbar/q_s)*fs1*fs0/vtp

   end subroutine calc_fs1

   complex function wparth_from_ratio(is,ef)
      use vars, only: pi
      use disprels, only: bessel, zet_in
      use vars, only: betap=>solver_betap, kperp=>solver_kperp, kpar=>solver_kpar
      use vars, only: vtp=>solver_vtp, nspec, spec=>solver_spec, susc
      use vars, only: vxmin, vxmax, vymin, vymax, vzmin, vzmax, delv, nbesmax
      use vars, only: elecdircontribution, EpsilonSokhotski_Plemelj, omega_val

      integer :: is
     !! species loop counter

      complex :: wparth 
     !! dimensional wparRth

      complex :: om
     !! complex frequency (TODO: remove, we used two omegas...)

      complex  :: numerator
     !! temp term

      complex :: denomenator
     !! temp term

      real :: lambdap
     !! modified bessel function argument

      real :: alphp
     !! \( T_{\perp}/T_{\parallel}_{ref} \)

      !Species Parameters defined locally
      real :: disp_tau
     !!Relative Temperature ratio.
     !!\(T_{ref}/T_{s}|_{\parallel}\)

      real :: disp_mu
     !!Relative Mass ratio.
     !!\(m_{ref}/m_{s}\)

      real :: disp_alph
     !!Temperature Anisotropy.
     !!\(T_{\perp}/T_{\parallel}_s\)

      real :: disp_Q
     !!Relative charge ratio.
     !!\(q_{ref}/q_{s}\)

      real :: disp_D
     !!Density Ratio.
     !!\(n_{s}/n_{ref}\)

      real :: disp_v
     !!Relative Drift, normalized to reference Alfven velocity
     !!\(v_{drift}/v_{A,ref}\)
     !! with \(v_{A,ref} = B/\sqrt{4 \pi n_{ref} m_{ref}}\).

      real :: Vdrifts

      complex :: ii = (0.0, 1.0)
     !! Imaginary unit (0+1i)

      complex :: fs1_uxxmom
     !! sigmaxx (conductivity tensor)

      !arrays that hold values on grid for efficiency
      real, allocatable, dimension(:) :: vvx, vvy, vvz
     !! Velocity grid values (norm: w_par_s)

      integer :: ivx, ivy, ivz
     !! Index for each velocity dimension

      integer :: ivxmin, ivxmax, ivymin, ivymax, ivzmin, ivzmax
     !! Index limits

      complex, allocatable, dimension(:, :, :, :) :: fs1_SP
      !! Perturbed Dist for all species with epsilon term related to Sokhotski–Plemelj theorem to compute moments.
      !! Only used is computemoments is true

      complex :: omega
     !! frequency of solution (with negative gamma implying damping)

      complex, dimension(1:3)       :: ef
     !! electric field eigenmode

      real::hatV_s
     !! normalized drift velocity

      real, allocatable, dimension(:, :, :, :) :: fs0
     !! Dimensionless equilibrium fs0

      real :: vperp
     !! Temp var used to store vperp = sqrt(vx**2 + vy**2) (in normalized units)

      real :: phi
     !! angle in velocity coordinates (cylindrical)

      complex :: Cval
     !! temp variable

      integer :: unit_number

      !COMPUTE NUMERICALLY----------------------------
      ivxmin = int(vxmin/delv)
      if (real(ivxmin) .ne. vxmin/delv) then
         call emit_warning(' '//'WARNING: vxmin not integer multiple of delv')
      end if
      ivxmax = int(vxmax/delv)
      if (real(ivxmax) .ne. vxmax/delv) then
         call emit_warning(' '//'WARNING: vxmax not integer multiple of delv')
      end if
      ivymin = int(vymin/delv)
      if (real(ivymin) .ne. vymin/delv) then
         call emit_warning(' '//'WARNING: vymin not integer multiple of delv')
      end if
      ivymax = int(vymax/delv)
      if (real(ivymax) .ne. vymax/delv) then
         call emit_warning(' '//'WARNING: vymax not integer multiple of delv')
      end if
      ivzmin = int(vzmin/delv)
      if (real(ivzmin) .ne. vzmin/delv) then
         call emit_warning(' '//'WARNING: vzmin not integer multiple of delv')
      end if
      ivzmax = int(vzmax/delv)
      if (real(ivzmax) .ne. vzmax/delv) then
         call emit_warning(' '//'WARNING: vzmax not integer multiple of delv')
      end if

      !Allocate velocity grid variables
      allocate (vvx(ivxmin:ivxmax)); vvx(:) = 0.
      allocate (vvy(ivymin:ivymax)); vvy(:) = 0.
      allocate (vvz(ivzmin:ivzmax)); vvz(:) = 0.
      !Populate velocity grid values in ideal range
      do ivx = ivxmin, ivxmax
         vvx(ivx) = real(ivx)*delv
      end do
      do ivy = ivymin, ivymax
         vvy(ivy) = real(ivy)*delv
      end do
      do ivz = ivzmin, ivzmax
         vvz(ivz) = real(ivz)*delv
      end do

      allocate (fs1_SP(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec))
      fs1_SP = 0.

      allocate (fs0(ivxmin:ivxmax, ivymin:ivymax, ivzmin:ivzmax, 1:nspec))
      fs0(:, :, :, :) = 0.

      alphp = spec(1)%alph_s
      disp_tau = spec(is)%tau_s
      disp_mu = spec(is)%mu_s
      disp_alph = spec(is)%alph_s
      disp_Q = spec(is)%Q_s
      disp_D = spec(is)%D_s
      disp_v = spec(is)%vv_s

      lambdap = kperp**2./2.
      lambdap = lambdap*(disp_Q**2.*disp_alph)/(disp_mu*disp_tau*alphp)
      Vdrifts = kpar*disp_v/sqrt(betap*alphp)
      !END COMPUTE NUMERICALLY----------------------------

      omega = -real(omega_val) - ii*aimag(omega_val)
      hatV_s = spec(is)%vv_s*sqrt(spec(is)%tau_s/(spec(is)%mu_s*betap))
      do ivx = ivxmin, ivxmax
         do ivy = ivymin, ivymax
            vperp = sqrt(vvx(ivx)*vvx(ivx) + vvy(ivy)*vvy(ivy))
            do ivz = ivzmin, ivzmax
               !Compute dimensionless equilibrium Distribution value, fs0
               fs0(ivx, ivy, ivz, is) = fs0hat(vperp, vvz(ivz), hatV_s, spec(is)%alph_s)
               !Compute perturbed  Distribution value, fs1
               phi = ATAN2(vvy(ivy), vvx(ivx))
               call calc_fs1(omega, vperp, vvz(ivz), phi, ef, ef, hatV_s, spec(is)%q_s, spec(is)%alph_s, &
                             spec(is)%tau_s, spec(is)%mu_s, spec(1)%alph_s, 1., &
                             (1., 0.), fs0(ivx, ivy, ivz, is), fs1_SP(ivx, ivy, ivz, is), EpsilonSokhotski_Plemelj, spec(is)%nu_ns)
            end do
         end do
      end do
      fs1_uxxmom = (0., 0.)
      do ivx = ivxmin, ivxmax
         fs1_uxxmom = fs1_uxxmom + vvx(ivx)*sum(sum(fs1_SP(ivx, :, :, is), 2), 1)*delv**3
      end do

      numerator = fs1_uxxmom
      !END COMPUTE NUMERICALLY----------------------------
      !TODO: evenutally implement analytical solution -
      !very low priority since this routine is only used to debug and numerical integral is accurate enough!

      om = omega_val

      !This block 'undos' the 'sign change' in calc_fs1
      if(disp_Q .gt. 0) then
         om = real(omega_val) - ii*aimag(omega_val) !TODO: handle omega better to make more readable!
         !!(this is basically just a stray minus sign...)
      else
         om =  -real(omega_val) - ii*aimag(omega_val)
      endif

      Cval = numerator/(sqrt(disp_alph)*ef(1)*pi**1.5*-1.0d0*(0.0d0, 1.0d0)*om*susc(is, 1, 1)*(disp_Q/disp_D)*vtp/betap)
      wparth_from_ratio = (Cval)**(1./3.)

      deallocate (fs1_SP, fs0)
      deallocate (vvx, vvy, vvz)

   end function wparth_from_ratio

   subroutine calc_wparth(omega, wparth, is,ef)
   !! wrapper function to compute dimensional thermal velocity

      use vars, only: omega_val

      complex, intent(in) :: omega
      !! freq of solution

      complex, intent(out) :: wparth
      !! dimensional parallel thermal velocity

      complex, dimension(1:3)       :: ef
      !! electric eigenmode

      complex :: ii = (0.0, 1.0)
      !! Imaginary unit (0+1i)

      integer :: is
      !! Spec conter

      !this is how we pass to wperp_from_ratio using rtsec (without modifying rtsec!)
      omega_val = -real(omega) - ii*aimag(omega) 

      !Due to numerical error, this can sometimes be complex/negative.
      !We allow this to absorb numerical error in some sense.
      !Forcing this to be postive and real produces (slightly less) accurate results! 
      wparth = wparth_from_ratio(is,ef) 
      !That is for most fs1 we expect to be easy to integrate, there is no difference!
      !But for hard to integrate fs1, there can be a lot of difference (as expected!)

   end subroutine calc_wparth

   subroutine check_nbesmax(vperpmax, tau_s, mu_s, aleph_r)
     !! We approximate the infitine sums, which include terms like j_n(b), as finite sums from n=-Nlarge to Nlarge.
     !! Since j_n(b) is pretty small when b = n/2,
     !!we just make sure that n is large enough for all b (which is related to vperp) values

     !As j_n(b) is small for b<n/2, nbesmax/2 should be greater than or equal to
     !b_s,max = |(kperp*q_s*vperp)/sqrt(mu_s*tau_s*aleph_r)| for all species
      use vars, only: kperp=>solver_kperp
      use vars, only: nbesmax

      real, intent(in)                      :: vperpmax
      !! max value to be computed in normalized velocity space

      real, intent(in)                      :: tau_s
      !! T_ref/T_s|_parallel

      real, intent(in)                      :: mu_s
      !! m_ref/m_s

      real, intent(in)                      :: aleph_r
      !! T_perp/T_parallel_R

      real                                  :: b_s
      !! argument to bessel functions (see calc_fs1)

      b_s = ABS(kperp*vperpmax/sqrt(mu_s*tau_s*aleph_r))

      if (nbesmax/2 < b_s) then
         call emit_warning(' '//"***************************************")
         call emit_warning(' '//"Warning in check_nbesmax in fpc.f90!!! (see for more info)")
         call emit_warning(' '//"nbesmax is too small!!!")
         call emit_warning( &
              ' '//"nbesmax should be great than b_s = ABS(kperp*vperpmax/sqrt(mu_s*tau_s*aleph_r)) for all species!!!")
         call emit_warning(' '//"***************************************")
      end if

   end subroutine check_nbesmax

end module fpc
