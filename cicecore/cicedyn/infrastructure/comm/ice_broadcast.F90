!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

 module ice_broadcast

!  This module contains all the broadcast routines, and send_to_master
!  for sending from one task to the master task only.  This
!  particular version contains MPI versions of these routines.
!
! author: Phil Jones, LANL
! Oct. 2004: Adapted from POP version by William H. Lipscomb, LANL

#ifndef NO_MPI
   use mpi   ! MPI Fortran module
   use ice_communicate, only: mpiR8, mpiR4, MPI_COMM_ICE, &
                              my_task, master_task, mpitag_master
#endif
   use ice_kinds_mod
   use ice_exit, only: abort_ice
   use icepack_intfc, only: icepack_warnings_flush, icepack_warnings_aborted

   implicit none
   private

   public  :: broadcast_scalar,         &
              broadcast_array,          &
              send_to_master

!-----------------------------------------------------------------------
!
!  generic interfaces for module procedures
!
!-----------------------------------------------------------------------

   interface broadcast_scalar
     module procedure broadcast_scalar_dbl,  &
                      broadcast_scalar_real, &
                      broadcast_scalar_int,  &
                      broadcast_scalar_log,  &
                      broadcast_scalar_char
   end interface

   interface broadcast_array
     module procedure broadcast_array_dbl_1d,  &
                      broadcast_array_real_1d, &
                      broadcast_array_int_1d,  &
                      broadcast_array_log_1d,  &
                      broadcast_array_char_1d, &
                      broadcast_array_dbl_2d,  &
                      broadcast_array_real_2d, &
                      broadcast_array_int_2d,  &
                      broadcast_array_log_2d,  &
                      broadcast_array_dbl_3d,  &
                      broadcast_array_real_3d, &
                      broadcast_array_int_3d,  &
                      broadcast_array_log_3d
   end interface

   interface send_to_master
     module procedure send_to_master_dbl,    &
                      send_to_master_dbl_1d, &
                      send_to_master_dbl_2d
   end interface

!***********************************************************************

 contains

!***********************************************************************

 subroutine broadcast_scalar_dbl(scalar, root_pe)

!  Broadcasts a scalar dbl variable from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_scalar interface.

   integer (int_kind), intent(in) :: &
      root_pe              ! processor number to broadcast from

   real (dbl_kind), intent(inout) :: &
      scalar               ! scalar to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: ierr  ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_scalar_dbl)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   call MPI_BCAST(scalar, 1, mpiR8, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

end subroutine broadcast_scalar_dbl

!***********************************************************************

subroutine broadcast_scalar_real(scalar, root_pe)

!  Broadcasts a scalar real variable from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_scalar interface.

   integer (int_kind), intent(in) :: &
      root_pe              ! processor number to broadcast from

   real (real_kind), intent(inout) :: &
      scalar               ! scalar to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: ierr  ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_scalar_real)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   call MPI_BCAST(scalar, 1, mpiR4, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_scalar_real

!***********************************************************************

subroutine broadcast_scalar_int(scalar, root_pe)

!  Broadcasts a scalar integer variable from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_scalar interface.

   integer (int_kind), intent(in) :: &
      root_pe              ! processor number to broadcast from

   integer (int_kind), intent(inout) :: &
      scalar                ! scalar to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: ierr  ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_scalar_int)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   call MPI_BCAST(scalar, 1, MPI_INTEGER, root_pe, MPI_COMM_ICE,ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_scalar_int

!***********************************************************************

subroutine broadcast_scalar_log(scalar, root_pe)

!  Broadcasts a scalar logical variable from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_scalar interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   logical (log_kind), intent(inout) :: &
     scalar               ! scalar to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     itmp,               &! local temporary
     ierr                 ! MPI error flag
   character(len=*), parameter :: subname = '(broadcast_scalar_log)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   if (scalar) then
     itmp = 1
   else
     itmp = 0
   endif

   call MPI_BCAST(itmp, 1, MPI_INTEGER, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)

   if (itmp == 1) then
     scalar = .true.
   else
     scalar = .false.
   endif
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_scalar_log

!***********************************************************************

subroutine broadcast_scalar_char(scalar, root_pe)

!  Broadcasts a scalar character variable from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_scalar interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   character (*), intent(inout) :: &
     scalar               ! scalar to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     clength,            &! length of character
     ierr                 ! MPI error flag
   character(len=*), parameter :: subname = '(broadcast_scalar_char)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   clength = len(scalar)

   call MPI_BCAST(scalar, clength, MPI_CHARACTER, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!--------------------------------------------------------------------

 end subroutine broadcast_scalar_char

!***********************************************************************

subroutine broadcast_array_dbl_1d(array, root_pe)

!  Broadcasts a vector dbl variable from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe           ! processor number to broadcast from

   real (dbl_kind), dimension(:), intent(inout) :: &
     array             ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     nelements,       &! size of array
     ierr              ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_dbl_1d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, mpiR8, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_dbl_1d

!***********************************************************************

subroutine broadcast_array_real_1d(array, root_pe)

!  Broadcasts a real vector from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   real (real_kind), dimension(:), intent(inout) :: &
     array                ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     nelements,          &! size of array to be broadcast
     ierr                 ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_real_1d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, mpiR4, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_real_1d

!***********************************************************************

subroutine broadcast_array_int_1d(array, root_pe)

!  Broadcasts an integer vector from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   integer (int_kind), dimension(:), intent(inout) :: &
       array              ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     nelements,          &! size of array to be broadcast
     ierr                 ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_int_1d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, MPI_INTEGER, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_int_1d

!***********************************************************************

subroutine broadcast_array_log_1d(array, root_pe)

!  Broadcasts a logical vector from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   logical (log_kind), dimension(:), intent(inout) :: &
     array                ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind), dimension(:), allocatable :: &
      array_int            ! temporary array for MPI bcast

   integer (int_kind) :: &
      nelements,          &! size of array to be broadcast
      ierr                 ! local MPI error flag

   character(len=*), parameter :: subname = '(broadcast_array_log_1d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)
   allocate(array_int(nelements))

   where (array)
     array_int = 1
   elsewhere
     array_int = 0
   end where

   call MPI_BCAST(array_int, nelements, MPI_INTEGER, root_pe, &
                  MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)

   where (array_int == 1)
     array = .true.
   elsewhere
     array = .false.
   end where

   deallocate(array_int)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_log_1d

!***********************************************************************

subroutine broadcast_array_char_1d(array, root_pe)

!  Broadcasts array of character strings from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   character (len=*), dimension(:), intent(inout) :: &
     array                ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     clength,            &! length of character
     ierr                 ! MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_char_1d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   clength = len(array(1))*size(array)

   call MPI_BCAST(array, clength, MPI_CHARACTER, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!--------------------------------------------------------------------

 end subroutine broadcast_array_char_1d

!***********************************************************************

 subroutine broadcast_array_dbl_2d(array, root_pe)

!  Broadcasts a dbl 2d array from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe           ! processor number to broadcast from

   real (dbl_kind), dimension(:,:), intent(inout) :: &
     array             ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
      nelements,         &! size of array
      ierr                ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_dbl_2d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, mpiR8, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_dbl_2d

!***********************************************************************

 subroutine broadcast_array_real_2d(array, root_pe)

!  Broadcasts a real 2d array from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   real (real_kind), dimension(:,:), intent(inout) :: &
     array                ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     nelements,          &! size of array to be broadcast
     ierr                 ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_real_2d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, mpiR4, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_real_2d

!***********************************************************************

 subroutine broadcast_array_int_2d(array, root_pe)

!  Broadcasts a 2d integer array from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   integer (int_kind), dimension(:,:), intent(inout) :: &
       array              ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     nelements,          &! size of array to be broadcast
     ierr                 ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_int_2d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, MPI_INTEGER, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_int_2d

!***********************************************************************

 subroutine broadcast_array_log_2d(array, root_pe)

!  Broadcasts a logical 2d array from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   logical (log_kind), dimension(:,:), intent(inout) :: &
     array                ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind), dimension(:,:), allocatable :: &
     array_int            ! temporary array for MPI bcast

   integer (int_kind) :: &
     nelements,          &! size of array to be broadcast
     ierr                 ! local MPI error flag

   character(len=*), parameter :: subname = '(broadcast_array_log_2d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)
   allocate(array_int(size(array,dim=1),size(array,dim=2)))

   where (array)
     array_int = 1
   elsewhere
     array_int = 0
   end where

   call MPI_BCAST(array_int, nelements, MPI_INTEGER, root_pe, &
                  MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)

   where (array_int == 1)
     array = .true.
   elsewhere
     array = .false.
   end where

   deallocate(array_int)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_log_2d

!***********************************************************************

 subroutine broadcast_array_dbl_3d(array, root_pe)

!  Broadcasts a double 3d array from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe           ! processor number to broadcast from

   real (dbl_kind), dimension(:,:,:), intent(inout) :: &
     array             ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     nelements,       &! size of array
     ierr              ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_dbl_3d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, mpiR8, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_dbl_3d

!***********************************************************************

 subroutine broadcast_array_real_3d(array, root_pe)

!  Broadcasts a real 3d array from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   real (real_kind), dimension(:,:,:), intent(inout) :: &
     array                ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     nelements,          &! size of array to be broadcast
     ierr                 ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_real_3d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, mpiR4, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_real_3d

!***********************************************************************

 subroutine broadcast_array_int_3d(array, root_pe)

!  Broadcasts an integer 3d array from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   integer (int_kind), dimension(:,:,:), intent(inout) :: &
       array              ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     nelements,          &! size of array to be broadcast
     ierr                 ! local MPI error flag
   character(len=*), parameter :: subname = '(broadcast_array_int_3d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)

   call MPI_BCAST(array, nelements, MPI_INTEGER, root_pe, MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_int_3d

!***********************************************************************

 subroutine broadcast_array_log_3d(array, root_pe)

!  Broadcasts a logical 3d array from one processor (root_pe)
!  to all other processors. This is a specific instance of the generic
!  broadcast\_array interface.

   integer (int_kind), intent(in) :: &
     root_pe              ! processor number to broadcast from

   logical (log_kind), dimension(:,:,:), intent(inout) :: &
     array                ! array to be broadcast

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind), dimension(:,:,:), allocatable :: &
     array_int            ! temporary array for MPI bcast

   integer (int_kind) :: &
     nelements,          &! size of array to be broadcast
     ierr                 ! local MPI error flag

   character(len=*), parameter :: subname = '(broadcast_array_log_3d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   nelements = size(array)
   allocate(array_int(size(array,dim=1), &
                      size(array,dim=2), &
                      size(array,dim=3)))

   where (array)
     array_int = 1
   elsewhere
     array_int = 0
   end where

   call MPI_BCAST(array_int, nelements, MPI_INTEGER, root_pe, &
                  MPI_COMM_ICE, ierr)
   call MPI_BARRIER(MPI_COMM_ICE, ierr)

   where (array_int == 1)
     array = .true.
   elsewhere
     array = .false.
   end where

   deallocate(array_int)
#endif

!-----------------------------------------------------------------------

 end subroutine broadcast_array_log_3d

!***********************************************************************

 subroutine send_to_master_dbl(scalar, src_pe)

!  Sends a dbl scalar from one processor (src_pe) to the master task.

   integer (int_kind), intent(in) :: &
     src_pe            ! processor number to send from

   real (dbl_kind), intent(inout) :: &
     scalar            ! scalar to be sent

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

#ifndef NO_MPI
   integer (int_kind) :: ierr
   integer (int_kind) :: status(MPI_STATUS_SIZE)
#endif
   character(len=*), parameter :: subname = '(send_to_master_dbl)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   if (src_pe == master_task) return

   if (my_task == src_pe) then
      call MPI_SEND(scalar, 1, mpiR8, master_task, mpitag_master, &
                    MPI_COMM_ICE, ierr)
   elseif (my_task == master_task) then
      call MPI_RECV(scalar, 1, mpiR8, src_pe, mpitag_master, &
                    MPI_COMM_ICE, status, ierr)
   endif
#endif

!-----------------------------------------------------------------------

 end subroutine send_to_master_dbl

!***********************************************************************

 subroutine send_to_master_dbl_1d(array, src_pe)

!  Sends a vector dbl variable from one processor (src_pe) to the master
!  task.

   integer (int_kind), intent(in) :: &
     src_pe            ! processor number to send from

   real (dbl_kind), dimension(:), intent(inout) :: &
     array             ! array to be sent

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

#ifndef NO_MPI
   integer (int_kind) :: ierr
   integer (int_kind) :: status(MPI_STATUS_SIZE)
#endif
   character(len=*), parameter :: subname = '(send_to_master_dbl_1d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   if (src_pe == master_task) return

   if (my_task == src_pe) then
      call MPI_SEND(array, size(array), mpiR8, master_task, mpitag_master, &
                    MPI_COMM_ICE, ierr)
   elseif (my_task == master_task) then
      call MPI_RECV(array, size(array), mpiR8, src_pe, mpitag_master, &
                    MPI_COMM_ICE, status, ierr)
   endif
#endif

!-----------------------------------------------------------------------

 end subroutine send_to_master_dbl_1d

!***********************************************************************

 subroutine send_to_master_dbl_2d(array, src_pe)

!  Sends a 2d dbl array from one processor (src_pe) to the master task.

   integer (int_kind), intent(in) :: &
     src_pe            ! processor number to send from

   real (dbl_kind), dimension(:,:), intent(inout) :: &
     array             ! array to be sent

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

#ifndef NO_MPI
   integer (int_kind) :: ierr
   integer (int_kind) :: status(MPI_STATUS_SIZE)
#endif
   character(len=*), parameter :: subname = '(send_to_master_dbl_2d)'

!-----------------------------------------------------------------------

#ifndef NO_MPI
   if (src_pe == master_task) return

   if (my_task == src_pe) then
      call MPI_SEND(array, size(array), mpiR8, master_task, mpitag_master, &
                    MPI_COMM_ICE, ierr)
   elseif (my_task == master_task) then
      call MPI_RECV(array, size(array), mpiR8, src_pe, mpitag_master, &
                    MPI_COMM_ICE, status, ierr)
   endif
#endif

!-----------------------------------------------------------------------

 end subroutine send_to_master_dbl_2d

!***********************************************************************

 end module ice_broadcast

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
