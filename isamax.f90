      integer function isamax(n,sx,incx)
!
!        FINDS THE INDEX OF ELEMENT HAVING MAX. ABSOLUTE VALUE.
!        JACK DONGARRA, LINPACK, 3/11/78.
!
      real sx(1),smax
      integer i,incx,ix,n
!
      isamax = 0
      if (n .lt. 0) stop
      if (n .eq. 0) return
      isamax = 1
      if (n .eq. 1) return
      if (incx .eq. 1) go to 20
!
!        CODE FOR INCREMENT NOT EQUAL TO 1
!
      ix = 1
      if (incx .le. 0) ix = (-n+1)*incx + 1
      smax = abs(sx(ix))
      ix = ix + incx
      do 10 i = 2,n
         if (abs(sx(ix)) .le. smax) go to 5
         isamax = i
         smax = abs(sx(ix))
    5    ix = ix + incx
   10 continue
      return
!
!        CODE FOR INCREMENT EQUAL TO 1
!
   20 smax = abs(sx(1))
      do 30 i = 2,n
         if (abs(sx(i)) .le. smax) go to 30
         isamax = i
         smax = abs(sx(i))
   30 continue
      return
      end
