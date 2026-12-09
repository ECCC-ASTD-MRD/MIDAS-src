      integer function ismin(n,sx,incx)
!
!        FINDS THE INDEX OF ELEMENT WITH MIN. VALUE.
!        JACK DONGARRA, LINPACK, 3/11/78.
!
      integer i,incx,ix,n
      real sx(1),smin
!
      ismin = 0
      if (n .lt. 0) stop
      if (n .eq. 0) return
      ismin = 1
      if (n .eq. 1) return
      if (incx .eq. 1) go to 20
!
!        CODE FOR INCREMENT NOT EQUAL TO 1
!
      ix = 1
      if (incx .le. 0) ix = (-n+1)*incx + 1
      smin = sx(ix)
      ix = ix + incx
      do 10 i = 2,n,1
        if (sx(ix) .ge. smin) go to 5
        ismin = i
        smin = sx(ix)
    5   ix = ix + incx
   10 continue
      return
!
!        CODE FOR INCREMENT EQUAL TO 1
!
   20 smin = sx(1)
      do 30 i = 2,n,1
        if (sx(i) .ge. smin) go to 30
        ismin = i
        smin = sx(i)
   30 continue
      return
      end
