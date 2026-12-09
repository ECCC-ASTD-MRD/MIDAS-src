      subroutine  scopy(n,sx,incx,sy,incy)
!
!     COPIES A VECTOR, X, TO A VECTOR, Y.
!     USES UNROLLED LOOPS FOR INCREMENTS EQUAL TO 1.
!     JACK DONGARRA, LINPACK, 3/11/78.
!
      real sx(1),sy(1)
      integer i,incx,incy,ix,iy,m,mp1,n
!
      if (n .lt. 0) stop
      if (n .eq. 0) return
      if (incx .eq. 1 .and. incy .eq. 1) go to 20
!
!        CODE FOR UNEQUAL INCREMENTS OR EQUAL INCREMENTS
!          NOT EQUAL TO 1
!
      ix = 1
      iy = 1
      if (incx .le. 0) ix = (-n+1)*incx + 1
      if (incy .le. 0) iy = (-n+1)*incy + 1
      do 10 i = 1,n
        sy(iy) = sx(ix)
        ix = ix + incx
        iy = iy + incy
   10 continue
      return
!
!        CODE FOR BOTH INCREMENTS EQUAL TO 1
!
!
!        CLEAN-UP LOOP
!
   20 m = mod(n,7)
      if (m .eq. 0) go to 40
      do 30 i = 1,m
        sy(i) = sx(i)
   30 continue
      if (n .lt. 7) return
   40 mp1 = m + 1
      do 50 i = mp1,n,7
        sy(i) = sx(i)
        sy(i+1) = sx(i+1)
        sy(i+2) = sx(i+2)
        sy(i+3) = sx(i+3)
        sy(i+4) = sx(i+4)
        sy(i+5) = sx(i+5)
        sy(i+6) = sx(i+6)
   50 continue
      return
      end
