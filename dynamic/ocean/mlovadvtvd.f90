! Conformal Cubic Atmospheric Model
    
! Copyright 2015-2026 Commonwealth Scientific Industrial Research Organisation (CSIRO)
    
! This file is part of the Conformal Cubic Atmospheric Model (CCAM)
!
! CCAM is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! CCAM is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with CCAM.  If not, see <http://www.gnu.org/licenses/>.

!------------------------------------------------------------------------------
    
module mlovadvtvd

implicit none

private
public mlovadv, mlontvd

integer, save :: mlontvd = 1       ! Vertical advection limiter (0=MC, 1=Superbee)

contains
    
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! This subroutine performs vertical advection based on JLMs TVD scheme

subroutine mlovadv(dtin,ww,uu,vv,ss,tt,mm,depdum,idzdum,ee,cnum)

use cc_mpi
use newmpar_m
use sflux_m, only : wrtemp

implicit none

integer, intent(in) :: cnum
integer ii,iq,its_g
integer, dimension(ifull) :: its
real, intent(in) :: dtin
real, dimension(ifull) :: dtnew
real, dimension(ifull,0:ol), intent(in) :: ww
real, dimension(ifull,ol), intent(in) :: depdum,idzdum
real, dimension(:,:), intent(inout) :: uu,vv,ss,tt,mm
real, dimension(:,:), intent(in) :: ee
real, dimension(ifull,ol) :: dzdum

call START_LOG(watervadv_begin)

dzdum = max(idzdum(:,:),1.E-10)
  
! reduce time step to ensure stability
dtnew(:) = dtin
do ii = 1,ol-1
  do iq = 1,ifull    
    if ( ee(iq,ii)>0.5 ) then
      ! this trick works if dzdum(iq,ii)<dzdum(iq,ii+1)
      dtnew(iq) = min(dtnew(iq),0.3*dzdum(iq,ii)/max(abs(ww(iq,ii)),1.E-12))
    end if
  end do
end do
its(:) = int(dtin/(dtnew(:)+0.01))+1
dtnew(:) = dtin/real(its(:))

its_g=maxval(its(:))
if (its_g>500) then
  write(6,*) "MLOVERT myid,cnum,its_g",myid,cnum,its_g
end if

!$acc data create(its,dtnew,ww,depdum,dzdum,ee)
!$acc update device(its,dtnew,ww,depdum,dzdum,ee)

!$omp parallel
!$omp sections

!$omp section
call mlotvd(its,dtnew,ww,uu,depdum,dzdum,ee)
!$omp section
call mlotvd(its,dtnew,ww,vv,depdum,dzdum,ee)
!$omp section
call mlotvd(its,dtnew,ww,ss,depdum,dzdum,ee)
!$omp section
call mlotvd(its,dtnew,ww,tt,depdum,dzdum,ee)
!$omp section
call mlotvd(its,dtnew,ww,mm,depdum,dzdum,ee)

!$acc wait
!$acc end data

!$omp end sections
!$omp end parallel

ss(1:ifull,:)=max(ss(1:ifull,:),0.)
tt(1:ifull,:)=max(tt(1:ifull,:),-wrtemp)

call END_LOG(watervadv_end)

return
end subroutine mlovadv

subroutine mlotvd(its,dtnew,ww,uu,depdum,dzdum,ee)

use cc_acc, only : async_length
use newmpar_m
!use sflux_m, only : wrttemp

implicit none

integer ii,i,iq,kp,kx,maxits
integer, save :: async_counter = -1
integer, dimension(ifull), intent(in) :: its
real, dimension(ifull), intent(in) :: dtnew
real, dimension(ifull,0:ol), intent(in) :: ww
real, dimension(ifull,ol), intent(in) :: depdum,dzdum
real, dimension(:,:), intent(inout) :: uu
real, dimension(ifull,0:ol) :: ff
real, dimension(ifull,0:ol) :: delu
real, dimension(:,:), intent(in) :: ee
real fl,fh,cc,rr

! f=(w*u) at half levels
! du/dt = u*dw/dz-df/dz = -w*du/dz

async_counter = mod( async_counter+1, async_length )
maxits = maxval(its(1:ifull))

!$acc enter data create(uu,delu,ff) async(async_counter)
!$acc update device(uu) async(async_counter)

!$acc parallel loop collapse(2) present(delu,uu,dzdum,ee) async(async_counter)
do ii = 1,ol-1
  do iq = 1,ifull
    delu(iq,ii) = (uu(iq,ii+1) - uu(iq,ii))*ee(iq,ii)*ee(iq,ii+1)
  end do
end do
!$acc end parallel loop
!$acc parallel loop present(ff,delu) async(async_counter)
do iq = 1,ifull
  ff(iq,0) = 0.
  ff(iq,ol) = 0.
  delu(iq,0) = 0.
  delu(iq,ol) = 0.
end do
!$acc end parallel loop
!$acc parallel loop collapse(2) present(ff,ww,delu,uu,dtnew,depdum,dzdum,ee) async(async_counter)
do ii = 1,ol-1
  do iq = 1,ifull
    ! +ve ww is downwards to the ocean floor
    kp = nint(sign(1.,ww(iq,ii)))
    kx = ii+(1-kp)/2 !  k for ww +ve,  k+1 for ww -ve
    rr = delu(iq,ii-kp)/(delu(iq,ii)+sign(1.E-20,delu(iq,ii)))
    fl = ww(iq,ii)*uu(iq,kx)
    if ( mlontvd==0 ) then ! MC
      cc = max(0.,min(2.*rr, 0.5+0.5*rr,2.)) ! MC
    else
      cc = max(0.,min(1.,2.*rr),min(2.,rr)) ! superbee    
    endif
    fh = ww(iq,ii)*0.5*(uu(iq,ii)+uu(iq,ii+1))             &
      - 0.5*(uu(iq,ii+1)-uu(iq,ii))*ww(iq,ii)**2*dtnew(iq) &
      /max(depdum(iq,ii+1)-depdum(iq,ii),1.E-10)
    ff(iq,ii) = fl + cc*(fh-fl)
    !ff(iq,ii)=ww(iq,ii)*0.5*(uu(iq,ii)+uu(iq,ii+1)) ! explicit        
    ff(iq,ii) = ff(iq,ii)*ee(iq,ii)*ee(iq,ii+1)
  end do
end do
!$acc end parallel loop
!$acc parallel loop collapse(2) present(its,ff,uu,ww,dtnew,dzdum,ee) async(async_counter)
do ii = 1,ol
  do iq = 1,ifull
    if ( ee(iq,ii)>0.5 ) then 
      uu(iq,ii) = uu(iq,ii) + dtnew(iq)*(uu(iq,ii)*(ww(iq,ii)-ww(iq,ii-1))   &
                   -ff(iq,ii)+ff(iq,ii-1))/dzdum(iq,ii)  
    end if
  end do  
end do  
!$acc end parallel loop

!$acc parallel loop present(delu,uu,dzdum,ee,ff,ww,dtnew,depdum,dzdum,its) &
!$acc   async(async_counter)
do iq = 1,ifull
  !$acc loop seq  
  do i = 2,maxits
    !$acc loop seq 
    do ii = 1,ol-1
      delu(iq,ii) = (uu(iq,ii+1) - uu(iq,ii))*ee(iq,ii)*ee(iq,ii+1)
    end do
    !$acc loop seq
    do ii = 1,ol-1
      ! +ve ww is downwards to the ocean floor
      kp = nint(sign(1.,ww(iq,ii)))
      kx = ii+(1-kp)/2 !  k for ww +ve,  k+1 for ww -ve
      rr = delu(iq,ii-kp)/(delu(iq,ii)+sign(1.E-20,delu(iq,ii)))
      fl = ww(iq,ii)*uu(iq,kx)
      if ( mlontvd==0 ) then ! MC
        cc = max(0.,min(2.*rr, 0.5+0.5*rr,2.)) ! MC
      else
        cc = max(0.,min(1.,2.*rr),min(2.,rr)) ! superbee            
      end if
      fh = ww(iq,ii)*0.5*(uu(iq,ii)+uu(iq,ii+1))             &
        - 0.5*(uu(iq,ii+1)-uu(iq,ii))*ww(iq,ii)**2*dtnew(iq) &
        /max(depdum(iq,ii+1)-depdum(iq,ii),1.E-10)
      ff(iq,ii) = fl + cc*(fh-fl)
      !ff(iq,ii)=ww(iq,ii)*0.5*(uu(iq,ii)+uu(iq,ii+1)) ! explicit        
      ff(iq,ii) = ff(iq,ii)*ee(iq,ii)*ee(iq,ii+1)
    end do
    if ( i<=its(iq) ) then
      !$acc loop seq 
      do ii = 1,ol
        if ( ee(iq,ii)>0.5 ) then 
          uu(iq,ii) = uu(iq,ii) + dtnew(iq)*(uu(iq,ii)*(ww(iq,ii)-ww(iq,ii-1))   &
                                 -ff(iq,ii)+ff(iq,ii-1))/dzdum(iq,ii)  
        end if
      end do
    end if
  end do ! i = 1,nits      
end do
!$acc end parallel loop

!$acc update self(uu) async(async_counter)
!$acc exit data delete(uu,delu,ff) async(async_counter)

return
end subroutine mlotvd

end module mlovadvtvd
