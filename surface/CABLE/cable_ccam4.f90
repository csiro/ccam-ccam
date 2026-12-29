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
    
! This model provides routines for packing and unpacking cable land-surface
! and carbon cycle data
    
module cable_ccam4
 
use cable_def_types_mod, only : air_type, balances_type, canopy_type, climate_type, met_type, radiation_type, &
                                roughness_type, soil_parameter_type, soil_snow_type, sum_flux_type,           &
                                veg_parameter_type, mp, r_2
use casavariable, only : casa_balance, casa_biome, casa_flux, casa_met, casa_pool
use newmpar_m, only : ntiles, imax, ifull
use phenvariable, only : phen_variable
use pop_types, only : pop_type, dp

implicit none

private
public tdata
public cable_pack, cable_unpack, pop_pack, pop_unpack
public cable_pack_t, cable_unpack_t, pop_pack_t, pop_unpack_t
    
type tiledata
  integer, dimension(:,:), allocatable :: tind
  integer, dimension(:,:), allocatable :: pind
  logical, dimension(:,:), allocatable :: tmap
  logical, dimension(:,:), allocatable :: pmap
  integer :: mp
  integer :: mp_pop
  integer :: maxnb
  integer :: toffset
  integer :: poffset
end type tiledata

type(tiledata), dimension(:), allocatable :: tdata

interface cable_pack
  module procedure cable_pack_r4_2_r4, cable_pack_r4_2_r8
  module procedure cable_pack_i4_2_i4, cable_pack_r4_2_i4
  module procedure cable_pack_i4_2_i8, cable_pack_r4_2_i8
  module procedure cable_pack_r4_2_r4_tile, cable_pack_r4_2_r8_tile
  module procedure cable_pack_i4_2_i4_tile, cable_pack_r4_2_i4_tile
  module procedure cable_pack_i4_2_i8_tile, cable_pack_r4_2_i8_tile
  module procedure cable_pack_r4_2_r4_map, cable_pack_r4_2_r8_map
  module procedure cable_pack_i4_2_i4_map, cable_pack_i4_2_i8_map
#ifndef i8r8
  module procedure cable_pack_r8_2_r8
  module procedure cable_pack_r8_2_r8_tile
  module procedure cable_pack_r8_2_r8_map
#endif
end interface

interface cable_pack_t
  module procedure cable_pack_t_r4_2_r8
  module procedure cable_pack_t_i4_2_i4
  module procedure cable_pack_t_r4_2_r4_tile
  module procedure cable_pack_t_r4_2_r4_map
  module procedure cable_pack_t_i4_2_i4_map
#ifndef i8r8
  module procedure cable_pack_t_r8_2_r8_tile
  module procedure cable_pack_t_r8_2_r8_map
#endif
end interface

interface cable_unpack
  module procedure cable_unpack_r4_2_r4, cable_unpack_r8_2_r4
  module procedure cable_unpack_r4_2_r4_tile, cable_unpack_r8_2_r4_tile
  module procedure cable_unpack_i4_2_i4_tile
#ifndef i8r8
  module procedure cable_unpack_r4_2_r8
  module procedure cable_unpack_r8_2_r8_tile
#endif
end interface

interface cable_unpack_t
  module procedure cable_unpack_t_r4_2_r4
  module procedure cable_unpack_t_r4_2_r4_tile
  module procedure cable_unpack_t_i4_2_i4_tile
#ifndef i8r8
  module procedure cable_unpack_t_r8_2_r8_tile
#endif
end interface

interface pop_pack
  module procedure pop_pack_r8_2_r8_tile, pop_pack_r8_2_r8_map
  module procedure pop_pack_i4_2_i4_tile, pop_pack_i4_2_i4_map
  module procedure pop_pack_i4_2_i8_tile, pop_pack_i4_2_i8_map
end interface

interface pop_pack_t
  module procedure pop_pack_t_r8_2_r8_map
  module procedure pop_pack_t_i4_2_i4_map
  module procedure pop_pack_t_i4_2_i8_map
end interface

interface pop_unpack
  module procedure pop_unpack_r8_2_r8_tile
  module procedure pop_unpack_i4_2_r8_tile
  module procedure pop_unpack_i8_2_r8_tile
end interface

interface pop_unpack_t
  module procedure pop_unpack_t_r8_2_r8_tile
  module procedure pop_unpack_t_i4_2_r8_tile
  module procedure pop_unpack_t_i8_2_r8_tile
end interface

contains

subroutine cable_pack_r4_2_r4(indata,outdata)
  real, dimension(ifull), intent(in) :: indata
  real(kind=4), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, js, je, tile

  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) = pack(real(indata(js:je),4),tdata(tile)%tmap(:,nb))
      end if  
    end do
  end do

end subroutine cable_pack_r4_2_r4

subroutine cable_pack_r4_2_r8(indata,outdata)
  real, dimension(ifull), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, js, je, tile

  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) = pack(real(indata(js:je),8),tdata(tile)%tmap(:,nb))
      end if  
    end do
  end do
  
end subroutine cable_pack_r4_2_r8

subroutine cable_pack_t_r4_2_r8(indata,outdata,tile)
  integer, intent(in) :: tile
  real, dimension(imax), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie

  do nb = 1,tdata(tile)%maxnb
    is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
    ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
    if ( is<=ie ) then
      outdata(is:ie) = pack(real(indata(:),8),tdata(tile)%tmap(:,nb))
    end if  
  end do
  
end subroutine cable_pack_t_r4_2_r8

subroutine cable_pack_r4_2_r4_tile(indata,outdata,inb)
  real, dimension(ifull), intent(in) :: indata
  real(kind=4), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      outdata(is:ie) = pack(real(indata(js:je),4),tdata(tile)%tmap(:,nb))
    end if  
  end do

end subroutine cable_pack_r4_2_r4_tile

subroutine cable_pack_t_r4_2_r4_tile(indata,outdata,nb,tile)
  integer, intent(in) :: tile
  integer, intent(in) :: nb
  integer :: is, ie
  real, dimension(imax), intent(in) :: indata
  real(kind=4), dimension(:), intent(inout) :: outdata

  is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
  ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
  if ( is<=ie ) then
    outdata(is:ie) = pack(real(indata(:),4),tdata(tile)%tmap(:,nb))
  end if  

end subroutine cable_pack_t_r4_2_r4_tile

subroutine cable_pack_r4_2_r8_tile(indata,outdata,inb)
  real, dimension(ifull), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      outdata(is:ie) = pack(real(indata(js:je),8),tdata(tile)%tmap(:,nb))
    end if  
  end do

end subroutine cable_pack_r4_2_r8_tile

subroutine cable_pack_r4_2_r4_map(indata,outdata,nmp)
  real, dimension(ifull), intent(in) :: indata
  real(kind=4), dimension(:), intent(inout) :: outdata
  integer, dimension(ifull), intent(in) :: nmp
  integer :: nb, is, ie, js, je, tile, iqt, iq, iqx

  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    if ( all( nmp(js)==nmp(js:je) ) ) then
      nb = nmp(js)
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) = pack(real(indata(js:je),4),tdata(tile)%tmap(:,nb))
      end if  
    else    
      do iq = js,je
        nb = nmp(iq)
        iqx = iq-js+1
        if ( tdata(tile)%tmap(iqx,nb) ) then
          is = tdata(tile)%tind(nb,1)  
          iqt = is + count( tdata(tile)%tmap(1:iqx,nb) ) - 1
          outdata(iqt) = indata(iq)
        end if
      end do  
    end if  
  end do    

end subroutine cable_pack_r4_2_r4_map

subroutine cable_pack_t_r4_2_r4_map(indata,outdata,nmp,tile)
  integer, intent(in) :: tile
  integer, dimension(imax), intent(in) :: nmp
  integer :: nb, is, ie, iqt, iq
  real, dimension(imax), intent(in) :: indata
  real(kind=4), dimension(:), intent(inout) :: outdata

  if ( all( nmp(1)==nmp(1:imax) ) ) then
    nb = nmp(1)
    is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
    ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
    if ( is<=ie ) then
      outdata(is:ie) = pack(real(indata(:),4),tdata(tile)%tmap(:,nb))
    end if  
  else    
    do iq = 1,imax
      nb = nmp(iq)
      if ( tdata(tile)%tmap(iq,nb) ) then
        iqt = count( tdata(tile)%tmap(1:iq,nb) )
        outdata(iqt) = indata(iq)
      end if
    end do  
  end if  

end subroutine cable_pack_t_r4_2_r4_map

subroutine cable_pack_r4_2_r8_map(indata,outdata,nmp)
  real, dimension(ifull), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer, dimension(ifull), intent(in) :: nmp
  integer :: nb, is, ie, js, je, tile, iqx, iqt, iq

  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    if ( all( nmp(js)==nmp(js:je) ) ) then
      nb = nmp(js)
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) = pack(real(indata(js:je),8),tdata(tile)%tmap(:,nb))
      end if  
    else    
      do iq = js,je   ! ifull
        nb = nmp(iq)
        iqx = iq-js+1 ! imax
        if ( tdata(tile)%tmap(iqx,nb) ) then
          is = tdata(tile)%tind(nb,1)  
          iqt = is + count( tdata(tile)%tmap(1:iqx,nb) ) - 1
          outdata(iqt) = indata(iq)
        end if
      end do   
    end if  
  end do   

end subroutine cable_pack_r4_2_r8_map

subroutine cable_pack_t_r4_2_r8_map(indata,outdata,nmp,tile)
  integer, intent(in) :: tile
  integer, dimension(imax), intent(in) :: nmp
  real, dimension(imax), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, iqt, iq

  if ( all( nmp(1)==nmp(1:imax) ) ) then
    nb = nmp(1)
    is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
    ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
    if ( is<=ie ) then
      outdata(is:ie) = pack(real(indata(:),8),tdata(tile)%tmap(:,nb))
    end if  
  else      
    do iq = 1,imax
      nb = nmp(iq) ! map this data to vegetation tile nb
      if ( tdata(tile)%tmap(iq,nb) ) then
        iqt = count( tdata(tile)%tmap(1:iq,nb) )
        outdata(iqt) = indata(iq)
      end if
    end do   
  end if  

end subroutine cable_pack_t_r4_2_r8_map

#ifndef i8r8
subroutine cable_pack_r8_2_r8(indata,outdata)
  real(kind=8), dimension(ifull), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, js, je, tile

  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) =  pack(indata(js:je),tdata(tile)%tmap(:,nb))
      end if  
    end do
  end do

end subroutine cable_pack_r8_2_r8

subroutine cable_pack_r8_2_r8_tile(indata,outdata,inb)
  real(kind=8), dimension(ifull), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      outdata(is:ie) =  pack(indata(js:je),tdata(tile)%tmap(:,nb))
    end if  
  end do
  
end subroutine cable_pack_r8_2_r8_tile

subroutine cable_pack_t_r8_2_r8_tile(indata,outdata,nb,tile)
  integer, intent(in) :: tile
  integer, intent(in) :: nb
  real(kind=8), dimension(imax), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer :: is, ie

  is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
  ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
  if ( is<=ie ) then
    outdata(is:ie) =  pack(indata(:),tdata(tile)%tmap(:,nb))
  end if  
  
end subroutine cable_pack_t_r8_2_r8_tile

subroutine cable_pack_r8_2_r8_map(indata,outdata,nmp)
  real(kind=8), dimension(ifull), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer, dimension(ifull), intent(in) :: nmp
  integer :: nb, is, ie, js, je, tile, iqx, iqt, iq

  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    if ( all( nmp(js)==nmp(js:je) ) ) then
      nb = nmp(js)
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) = pack(indata(js:je),tdata(tile)%tmap(:,nb))
      end if  
    else    
      do iq = js,je
        nb = nmp(iq)
        iqx = iq - js + 1
        if ( tdata(tile)%tmap(iqx,nb) ) then
          is = tdata(tile)%tind(nb,1)  
          iqt = is + count( tdata(tile)%tmap(1:iqx,nb) ) - 1
          outdata(iqt) = indata(iq)
        end if
      end do 
    end if  
  end do   

end subroutine cable_pack_r8_2_r8_map

subroutine cable_pack_t_r8_2_r8_map(indata,outdata,nmp,tile)
  integer, intent(in) :: tile
  integer, dimension(imax), intent(in) :: nmp
  integer :: nb, is, ie, iqt, iq
  real(kind=8), dimension(imax), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata

  if ( all( nmp(1)==nmp(1:imax) ) ) then
    nb = nmp(1)
    is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
    ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
    if ( is<=ie ) then
      outdata(is:ie) = pack(indata(:),tdata(tile)%tmap(:,nb))
    end if  
  else    
    do iq = 1,imax
      nb = nmp(iq)
      if ( tdata(tile)%tmap(iq,nb) ) then
        iqt = count( tdata(tile)%tmap(1:iq,nb) )
        outdata(iqt) = indata(iq)
      end if
    end do 
  end if  

end subroutine cable_pack_t_r8_2_r8_map
#endif

subroutine cable_pack_i4_2_i4(indata,outdata)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, js, je, tile

  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) =  pack(int(indata(js:je),4),tdata(tile)%tmap(:,nb))
      end if  
    end do
  end do

end subroutine cable_pack_i4_2_i4

subroutine cable_pack_i4_2_i4_tile(indata,outdata,inb)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      outdata(is:ie) =  pack(int(indata(js:je),4),tdata(tile)%tmap(:,nb))
    end if  
  end do

end subroutine cable_pack_i4_2_i4_tile

subroutine cable_pack_t_i4_2_i4(indata,outdata,tile)
  integer, intent(in) :: tile
  integer, dimension(imax), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie

  do nb = 1,tdata(tile)%maxnb
    is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
    ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
    if ( is<=ie ) then
      outdata(is:ie) =  pack(int(indata(:),4),tdata(tile)%tmap(:,nb))
    end if
  end do  

end subroutine cable_pack_t_i4_2_i4

subroutine cable_pack_i4_2_i4_map(indata,outdata,nmp)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer, dimension(ifull), intent(in) :: nmp
  integer :: nb, is, ie, js, je, tile, iqx, iqt, iq

  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    if ( all( nmp(js)==nmp(js:je) ) ) then
      nb = nmp(js)
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) = pack(int(indata(js:je),4),tdata(tile)%tmap(:,nb))
      end if  
    else    
      do iq = js,je
        nb = nmp(iq)
        iqx = iq-js+1
        if ( tdata(tile)%tmap(iqx,nb) ) then
          is = tdata(tile)%tind(nb,1)  
          iqt = is + count( tdata(tile)%tmap(1:iqx,nb) ) - 1
          outdata(iqt) = int(indata(iq),4)
        end if
      end do 
    end if  
  end do    

end subroutine cable_pack_i4_2_i4_map

subroutine cable_pack_t_i4_2_i4_map(indata,outdata,nmp,tile)
  integer, intent(in) :: tile
  integer, dimension(imax), intent(in) :: nmp
  integer :: nb, is, ie, iqt, iq
  integer, dimension(imax), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata

  if ( all( nmp(1)==nmp(1:imax) ) ) then
    nb = nmp(1)
    is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
    ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
    if ( is<=ie ) then
      outdata(is:ie) = pack(int(indata(:),4),tdata(tile)%tmap(:,nb))
    end if  
  else    
    do iq = 1,imax
      nb = nmp(iq)
      if ( tdata(tile)%tmap(iq,nb) ) then
        iqt = count( tdata(tile)%tmap(1:iq,nb) )
        outdata(iqt) = int(indata(iq),4)
      end if
    end do 
  end if  

end subroutine cable_pack_t_i4_2_i4_map

subroutine cable_pack_i4_2_i8_map(indata,outdata,nmp)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=8), dimension(:), intent(inout) :: outdata
  integer, dimension(ifull), intent(in) :: nmp
  integer :: nb, is, ie, js, je, tile, iqx, iqt, iq

  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    if ( all( nmp(js)==nmp(js:je) ) ) then
      nb = nmp(js)
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) = pack(real(indata(js:je),4),tdata(tile)%tmap(:,nb))
      end if  
    else    
      do iq = js,je
        nb = nmp(iq)
        iqx = iq-js+1
        if ( tdata(tile)%tmap(iqx,nb) ) then
          is = tdata(tile)%tind(nb,1)  
          iqt = is + count( tdata(tile)%tmap(1:iqx,nb) ) - 1
          outdata(iqt) = indata(iq)
        end if
      end do 
    end if  
  end do    

end subroutine cable_pack_i4_2_i8_map

subroutine cable_pack_i4_2_i8(indata,outdata)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=8), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, js, je, tile

  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) =  pack(int(indata(js:je),8),tdata(tile)%tmap(:,nb))
      end if  
    end do
  end do

end subroutine cable_pack_i4_2_i8

subroutine cable_pack_i4_2_i8_tile(indata,outdata,inb)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=8), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      outdata(is:ie) =  pack(int(indata(js:je),8),tdata(tile)%tmap(:,nb))
    end if  
  end do

end subroutine cable_pack_i4_2_i8_tile

subroutine cable_pack_r4_2_i4(indata,outdata)
  real, dimension(ifull), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, js, je, tile

  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) =  pack(nint(indata(js:je),4),tdata(tile)%tmap(:,nb))
      end if  
    end do
  end do

end subroutine cable_pack_r4_2_i4

subroutine cable_pack_r4_2_i4_tile(indata,outdata,inb)
  real, dimension(ifull), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      outdata(is:ie) =  pack(nint(indata(js:je),4),tdata(tile)%tmap(:,nb))
    end if  
  end do

end subroutine cable_pack_r4_2_i4_tile

subroutine cable_pack_r4_2_i8(indata,outdata)
  real, dimension(ifull), intent(in) :: indata
  integer(kind=8), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, js, je, tile

  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) =  pack(nint(indata(js:je),8),tdata(tile)%tmap(:,nb))
      end if  
    end do
  end do

end subroutine cable_pack_r4_2_i8

subroutine cable_pack_r4_2_i8_tile(indata,outdata,inb)
  real, dimension(ifull), intent(in) :: indata
  integer(kind=8), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      outdata(is:ie) =  pack(nint(indata(js:je),8),tdata(tile)%tmap(:,nb))
    end if  
  end do

end subroutine cable_pack_r4_2_i8_tile

subroutine cable_unpack_r4_2_r4(indata,outdata)
  real(kind=4), dimension(:), intent(in) :: indata
  real, dimension(ifull), intent(inout) :: outdata
  integer :: is, ie, js, je, tile, nb

  do tile = 1,ntiles
    js = 1 + (tile-1)*imax
    je = tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(js:je) = outdata(js:je) + unpack(real(indata(is:ie)),tdata(tile)%tmap(:,nb),0.)
      end if  
    end do
  end do

end subroutine cable_unpack_r4_2_r4

subroutine cable_unpack_t_r4_2_r4(indata,outdata,tile)
  integer, intent(in) :: tile
  integer :: is, ie, nb
  real(kind=4), dimension(:), intent(in) :: indata
  real, dimension(imax), intent(inout) :: outdata

  do nb = 1,tdata(tile)%maxnb
    is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
    ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
    if ( is<=ie ) then
      outdata(:) = outdata(:) + unpack(real(indata(is:ie)),tdata(tile)%tmap(:,nb),0.)
    end if  
  end do

end subroutine cable_unpack_t_r4_2_r4

subroutine cable_unpack_r8_2_r4(indata,outdata)
  real(kind=8), dimension(:), intent(in) :: indata
  real, dimension(ifull), intent(inout) :: outdata
  integer :: is, ie, js, je, tile, nb

  do tile =1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(js:je) = outdata(js:je) + unpack(real(indata(is:ie)),tdata(tile)%tmap(:,nb),0.)
      end if  
    end do
  end do

end subroutine cable_unpack_r8_2_r4

subroutine cable_unpack_r4_2_r4_tile(indata,outdata,inb)
  real(kind=4), dimension(:), intent(in) :: indata
  real, dimension(ifull), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: is, ie, js, je, tile, nb

  nb = inb
  do tile = 1,ntiles
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(js:je) = unpack(real(indata(is:ie)),tdata(tile)%tmap(:,nb),outdata(js:je))
    end if  
  end do

end subroutine cable_unpack_r4_2_r4_tile

subroutine cable_unpack_t_r4_2_r4_tile(indata,outdata,nb,tile)
  integer, intent(in) :: tile
  integer, intent(in) :: nb
  real(kind=4), dimension(:), intent(in) :: indata
  real, dimension(imax), intent(inout) :: outdata
  integer :: is, ie

  is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
  ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
  if ( is<=ie ) then
    outdata(:) = unpack(real(indata(is:ie)),tdata(tile)%tmap(:,nb),outdata(:))
  end if  

end subroutine cable_unpack_t_r4_2_r4_tile

subroutine cable_unpack_r8_2_r4_tile(indata,outdata,inb)
  real(kind=8), dimension(:), intent(in) :: indata
  real, dimension(ifull), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: is, ie, js, je, tile, nb

  nb = inb
  do tile = 1,ntiles
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(js:je) = unpack(real(indata(is:ie)),tdata(tile)%tmap(:,nb),outdata(js:je))
    end if  
  end do

end subroutine cable_unpack_r8_2_r4_tile

subroutine cable_unpack_i4_2_i4_tile(indata,outdata,inb)
  integer, dimension(:), intent(in) :: indata
  integer, dimension(ifull), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: is, ie, js, je, tile, nb

  nb = inb
  do tile = 1,ntiles
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(js:je) = unpack(indata(is:ie),tdata(tile)%tmap(:,nb),outdata(js:je))
    end if  
  end do

end subroutine cable_unpack_i4_2_i4_tile

subroutine cable_unpack_t_i4_2_i4_tile(indata,outdata,nb,tile)
  integer, intent(in) :: tile
  integer, intent(in) :: nb
  integer :: is, ie
  integer, dimension(:), intent(in) :: indata
  integer, dimension(imax), intent(inout) :: outdata

  is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
  ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
  if ( is<=ie ) then
    outdata(:) = unpack(indata(is:ie),tdata(tile)%tmap(:,nb),outdata(:))
  end if  

end subroutine cable_unpack_t_i4_2_i4_tile

#ifndef i8r8
subroutine cable_unpack_r4_2_r8(indata,outdata)
  real(kind=4), dimension(:), intent(in) :: indata
  real(kind=8), dimension(ifull), intent(inout) :: outdata
  integer :: is, ie, js, je, tile, nb

  do tile =1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    do nb = 1,tdata(tile)%maxnb
      is = tdata(tile)%tind(nb,1)
      ie = tdata(tile)%tind(nb,2)
      if ( is<=ie ) then
        outdata(js:je) = outdata(js:je) + unpack(real(indata(is:ie),8),tdata(tile)%tmap(:,nb),0._8)
      end if  
    end do
  end do

end subroutine cable_unpack_r4_2_r8

subroutine cable_unpack_r8_2_r8_tile(indata,outdata,inb)
  real(kind=8), dimension(:), intent(in) :: indata
  real(kind=8), dimension(ifull), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: is, ie, js, je, tile, nb

  nb = inb
  do tile = 1,ntiles
    is = tdata(tile)%tind(nb,1)
    ie = tdata(tile)%tind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(js:je) = unpack(indata(is:ie),tdata(tile)%tmap(:,nb),outdata(js:je))
    end if  
  end do

end subroutine cable_unpack_r8_2_r8_tile

subroutine cable_unpack_t_r8_2_r8_tile(indata,outdata,nb,tile)
  integer, intent(in) :: tile
  integer, intent(in) :: nb
  real(kind=8), dimension(:), intent(in) :: indata
  real(kind=8), dimension(imax), intent(inout) :: outdata
  integer :: is, ie

  is = tdata(tile)%tind(nb,1) - tdata(tile)%toffset
  ie = tdata(tile)%tind(nb,2) - tdata(tile)%toffset
  if ( is<=ie ) then
    outdata(:) = unpack(indata(is:ie),tdata(tile)%tmap(:,nb),outdata(:))
  end if  

end subroutine cable_unpack_t_r8_2_r8_tile
#endif

subroutine pop_pack_r8_2_r8_tile(indata,outdata,inb)
  real(kind=8), dimension(ifull), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax      
    is = tdata(tile)%pind(nb,1)
    ie = tdata(tile)%pind(nb,2)
    if ( is<=ie ) then
      outdata(is:ie) = pack(indata(js:je),tdata(tile)%pmap(:,nb))
    end if  
  end do

end subroutine pop_pack_r8_2_r8_tile

subroutine pop_pack_r8_2_r8_map(indata,outdata,nmp)
  real(kind=8), dimension(ifull), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer, dimension(ifull), intent(in) :: nmp
  integer :: nb, is, ie, js, je, tile, iqx, iqt, iq

  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    if ( all( nmp(js)==nmp(js:je) ) ) then
      nb = nmp(js)  
      is = tdata(tile)%pind(nb,1)
      ie = tdata(tile)%pind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) =  pack(indata(js:je),tdata(tile)%pmap(:,nb))
      end if  
    else  
      do iq = js,je
        nb = nmp(iq)
        iqx = iq-js+1
        if ( tdata(tile)%pmap(iqx,nb) ) then
          is = tdata(tile)%pind(nb,1)  
          iqt = is + count( tdata(tile)%pmap(1:iqx,nb) ) - 1
          outdata(iqt) = indata(iq)
        end if
      end do 
    end if  
  end do

end subroutine pop_pack_r8_2_r8_map

subroutine pop_pack_t_r8_2_r8_map(indata,outdata,nmp,tile)
  integer, intent(in) :: tile
  integer, dimension(imax), intent(in) :: nmp
  real(kind=8), dimension(imax), intent(in) :: indata
  real(kind=8), dimension(:), intent(inout) :: outdata
  integer :: nb, is, ie, iqt, iq

  if ( all( nmp(1)==nmp(1:imax) ) ) then
    nb = nmp(1)  
    is = tdata(tile)%pind(nb,1) - tdata(tile)%poffset
    ie = tdata(tile)%pind(nb,2) - tdata(tile)%poffset
    if ( is<=ie ) then
      outdata(is:ie) = pack(indata(:),tdata(tile)%pmap(:,nb))
    end if  
  else  
    do iq = 1,imax
      nb = nmp(iq)
      if ( tdata(tile)%pmap(iq,nb) ) then
        iqt = count( tdata(tile)%pmap(1:iq,nb) )
        outdata(iqt) = indata(iq)
      end if
    end do 
  end if  
  
end subroutine pop_pack_t_r8_2_r8_map

subroutine pop_pack_i4_2_i4_tile(indata,outdata,inb)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    is = tdata(tile)%pind(nb,1)
    ie = tdata(tile)%pind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(is:ie) =  pack(int(indata(js:je),4),tdata(tile)%pmap(:,nb))
    end if  
  end do

end subroutine pop_pack_i4_2_i4_tile

subroutine pop_pack_i4_2_i4_map(indata,outdata,nmp)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer, dimension(ifull), intent(in) :: nmp
  integer :: nb, is, ie, js, je, tile, iqx, iqt, iq

  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    if ( all( nmp(js)==nmp(js:je) ) ) then
      nb = nmp(js)  
      is = tdata(tile)%pind(nb,1)
      ie = tdata(tile)%pind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) =  pack(indata(js:je),tdata(tile)%pmap(:,nb))
      end if  
    else  
      do iq = js,je
        nb = nmp(iq)
        iqx = iq-js+1
        if ( tdata(tile)%pmap(iqx,nb) ) then
          is = tdata(tile)%pind(nb,1)  
          iqt = is + count( tdata(tile)%pmap(1:iqx,nb) ) - 1
          outdata(iqt) = indata(iq)
        end if
      end do 
    end if  
  end do

end subroutine pop_pack_i4_2_i4_map

subroutine pop_pack_t_i4_2_i4_map(indata,outdata,nmp,tile)
  integer, intent(in) :: tile
  integer, dimension(imax), intent(in) :: indata
  integer(kind=4), dimension(:), intent(inout) :: outdata
  integer, dimension(imax), intent(in) :: nmp
  integer :: nb, is, ie, iqt, iq

  if ( all( nmp(1)==nmp(1:imax) ) ) then
    nb = nmp(1)
    is = tdata(tile)%pind(nb,1) - tdata(tile)%poffset
    ie = tdata(tile)%pind(nb,2) - tdata(tile)%poffset
    if ( is<=ie ) then
      outdata(is:ie) =  pack(indata(:),tdata(tile)%pmap(:,nb))
    end if  
  else  
    do iq = 1,imax
      nb = nmp(iq)
      if ( tdata(tile)%pmap(iq,nb) ) then
        iqt = count( tdata(tile)%pmap(1:iq,nb) )
        outdata(iqt) = indata(iq)
      end if
    end do 
  end if  
  
end subroutine pop_pack_t_i4_2_i4_map

subroutine pop_pack_i4_2_i8_tile(indata,outdata,inb)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=8), dimension(:), intent(inout) :: outdata
  integer, intent(in) :: inb
  integer :: nb, is, ie, js, je, tile

  nb = inb
  do tile = 1,ntiles
    is = tdata(tile)%pind(nb,1)
    ie = tdata(tile)%pind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(is:ie) =  pack(int(indata(js:je),8),tdata(tile)%pmap(:,nb))
    end if  
  end do

end subroutine pop_pack_i4_2_i8_tile

subroutine pop_pack_i4_2_i8_map(indata,outdata,nmp)
  integer, dimension(ifull), intent(in) :: indata
  integer(kind=8), dimension(:), intent(inout) :: outdata
  integer, dimension(ifull), intent(in) :: nmp
  integer :: nb, is, ie, js, je, tile, iqx, iqt, iq

  do tile = 1,ntiles
    js=1+(tile-1)*imax
    je=tile*imax
    if ( all( nmp(js)==nmp(js:je) ) ) then
      nb = nmp(js)  
      is = tdata(tile)%pind(nb,1)
      ie = tdata(tile)%pind(nb,2)
      if ( is<=ie ) then
        outdata(is:ie) =  pack(indata(js:je),tdata(tile)%pmap(:,nb))
      end if  
    else  
      do iq = js,je
        nb = nmp(iq)
        iqx = iq-js+1
        if ( tdata(tile)%pmap(iqx,nb) ) then
          is = tdata(tile)%pind(nb,1)  
          iqt = is + count( tdata(tile)%pmap(1:iqx,nb) ) - 1
          outdata(iqt) = indata(iq)
        end if
      end do 
    end if  
  end do

end subroutine pop_pack_i4_2_i8_map

subroutine pop_pack_t_i4_2_i8_map(indata,outdata,nmp,tile)
  integer, intent(in) :: tile
  integer, dimension(imax), intent(in) :: indata
  integer(kind=8), dimension(:), intent(inout) :: outdata
  integer, dimension(imax), intent(in) :: nmp
  integer :: nb, is, ie, iqt, iq

  if ( all( nmp(1)==nmp(1:imax) ) ) then
    nb = nmp(1)
    is = tdata(tile)%pind(nb,1) - tdata(tile)%poffset
    ie = tdata(tile)%pind(nb,2) - tdata(tile)%poffset
    if ( is<=ie ) then
      outdata(is:ie) =  pack(indata(:),tdata(tile)%pmap(:,nb))
    end if  
  else  
    do iq = 1,imax
      nb = nmp(iq)
      if ( tdata(tile)%pmap(iq,nb) ) then
        iqt = count( tdata(tile)%pmap(1:iq,nb) )
        outdata(iqt) = indata(iq)
      end if
    end do 
  end if  

end subroutine pop_pack_t_i4_2_i8_map

subroutine pop_unpack_r8_2_r8_tile(indata,outdata,inb)
  real(kind=8), dimension(:), intent(in) :: indata
  real(kind=8), dimension(ifull), intent(out) :: outdata
  integer, intent(in) :: inb
  integer :: is, ie, js, je, tile, nb

  nb = inb
  do tile =1,ntiles
    is = tdata(tile)%pind(nb,1)
    ie = tdata(tile)%pind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(js:je) = unpack(indata(is:ie),tdata(tile)%pmap(:,nb),0._8)
    end if  
  end do

end subroutine pop_unpack_r8_2_r8_tile

subroutine pop_unpack_t_r8_2_r8_tile(indata,outdata,nb,tile)
  integer, intent(in) :: tile
  integer, intent(in) :: nb
  integer :: is, ie 
  real(kind=8), dimension(:), intent(in) :: indata
  real(kind=8), dimension(imax), intent(out) :: outdata

  is = tdata(tile)%pind(nb,1) - tdata(tile)%poffset
  ie = tdata(tile)%pind(nb,2) - tdata(tile)%poffset
  if ( is<=ie ) then
    outdata(:) = unpack(indata(is:ie),tdata(tile)%pmap(:,nb),0._8)
  end if  

end subroutine pop_unpack_t_r8_2_r8_tile

subroutine pop_unpack_i4_2_r8_tile(indata,outdata,inb)
  integer(kind=4), dimension(:), intent(in) :: indata
  real(kind=8), dimension(ifull), intent(out) :: outdata
  integer, intent(in) :: inb
  integer :: is, ie, js, je, tile, nb

  nb = inb
  do tile =1,ntiles
    is = tdata(tile)%pind(nb,1)
    ie = tdata(tile)%pind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(js:je) = unpack(real(indata(is:ie),8),tdata(tile)%pmap(:,nb),0._8)
    end if  
  end do

end subroutine pop_unpack_i4_2_r8_tile

subroutine pop_unpack_t_i4_2_r8_tile(indata,outdata,nb,tile)
  integer, intent(in) :: tile
  integer, intent(in) :: nb
  integer :: is, ie
  integer(kind=4), dimension(:), intent(in) :: indata
  real(kind=8), dimension(imax), intent(out) :: outdata

  is = tdata(tile)%pind(nb,1) - tdata(tile)%poffset
  ie = tdata(tile)%pind(nb,2) - tdata(tile)%poffset
  if ( is<=ie ) then
    outdata(:) = unpack(real(indata(is:ie),8),tdata(tile)%pmap(:,nb),0._8)
  end if  

end subroutine pop_unpack_t_i4_2_r8_tile

subroutine pop_unpack_i8_2_r8_tile(indata,outdata,inb)
  integer(kind=8), dimension(:), intent(in) :: indata
  real(kind=8), dimension(ifull), intent(out) :: outdata
  integer, intent(in) :: inb
  integer :: is, ie, js, je, tile, nb

  nb = inb
  do tile =1,ntiles
    is = tdata(tile)%pind(nb,1)
    ie = tdata(tile)%pind(nb,2)
    if ( is<=ie ) then
      js=1+(tile-1)*imax
      je=tile*imax
      outdata(js:je) = unpack(real(indata(is:ie),8),tdata(tile)%pmap(:,nb),0._8)
    end if  
  end do

end subroutine pop_unpack_i8_2_r8_tile

subroutine pop_unpack_t_i8_2_r8_tile(indata,outdata,nb,tile)
  integer, intent(in) :: tile
  integer, intent(in) :: nb
  integer :: is, ie
  integer(kind=8), dimension(:), intent(in) :: indata
  real(kind=8), dimension(imax), intent(out) :: outdata

  is = tdata(tile)%pind(nb,1) - tdata(tile)%poffset
  ie = tdata(tile)%pind(nb,2) - tdata(tile)%poffset
  if ( is<=ie ) then
    outdata(:) = unpack(real(indata(is:ie),8),tdata(tile)%pmap(:,nb),0._8)
  end if  

end subroutine pop_unpack_t_i8_2_r8_tile

end module cable_ccam4
