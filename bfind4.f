	subroutine bfind4(Bg,Ag,fg)
C  Four-moment 2PT-MF fit (Desjarlais 2013 PRE 88, 062145, Eqs. 19, 20 and 30 as cited in main.f): the gas memory-function
C  parameters (Ag, Bg) and the gas fraction fg such that the gas component plus a two-oscillator solid reproduce the VDOS
C  moments M2, M4, M6 and M8 (fmom0(2..5)).
C
C  For a given Bg, bcalc fixes Ag and fg (Eqs. 19-20), so the gas-subtracted ("solid residual") moments
C  m_k = M_2k - fg*G_k(Ag,Bg), k = 0..4 (m_0 = 1 - fg), are known, and the two oscillators (A1, f1), (A2, f2) that
C  reproduce m_0..m_3 are the unique two-point Gauss quadrature of that residual (function bfind4r below). The original
C  three-unknown Broyden system of funcv (ibtyp = 4) therefore reduces exactly to ONE equation,
C      R(Bg) = f1*A1**4 + f2*A2**4 - m_4 = 0  (= -det H3 / det H2 of the residual Hankel matrices).
C  R(Bg) has in general two zeros separated by a pole at the one-oscillator (bfind2) solution where det H2 = 0: the zero
C  below the pole has a positive two-oscillator solid; the zero above it carries a small NEGATIVE oscillator weight at a
C  very high frequency. Broyden started from the bfind2 point (next to the pole) could land on either.
C
C  Rule: scan Bg on a log grid, bracket the sign changes of R that are not poles (det H2 keeps its sign), polish with
C  zbrent, and return the SMALLEST Bg whose decomposition is admissible: f1 > 0, f2 > 0 and 0 < A2 <= A1 <= (pi/potim)**2
C  (oscillators inside the Nyquist window of the spectrum the moments were computed from). If no admissible zero exists
C  the four-moment fit has no physical solution: Bg = -1, Ag = 0, fg = 0 are returned with a message (the entropy of that
C  route then becomes NaN rather than a wrong number; bfindm resets a negative Bg to 0.01 for its own start).
	include 'P1'
	include 'const.inc'
	external bfind4r
	real bfind4r,zbrent
	real fmom0(5)
	real, parameter :: bmin = 1.e-6, bmax = 1.e4
	integer, parameter :: ndecade = 200
	common /momcom/ ibtyp,ffind,zfind,z0,g0,d0,f0,fmom0
	common /bfind4c/ A1,A2,f1,f2,detH2,ivalid
	pi = 4.*atan(1.)
	omax2 = (pi/potim)**2
	nscan = nint(ndecade*log10(bmax/bmin)) + 1
	bprev = bmin
	rprev = bfind4r(bprev)
	dprev = detH2
	iprev = ivalid
	do 10 i = 2, nscan
	 b = bmin*(bmax/bmin)**(float(i-1)/float(nscan-1))
	 r = bfind4r(b)
	 d = detH2
	 if (iprev .eq. 1 .and. ivalid .eq. 1 .and. rprev*r .lt. 0. .and. dprev*d .gt. 0.) then
	  broot = zbrent(bfind4r,bprev,b,1.e-12*b)
C  zbrent stops at ~6e-8 relative (its EPS is single precision); a few secant steps bring R to roundoff
	  r0 = bfind4r(broot)
	  do 11 k = 1, 4
	   b1 = broot*(1. + 1.e-7)
	   r1 = bfind4r(b1)
	   if (r1 .ne. r0) broot = broot - r0*(b1 - broot)/(r1 - r0)
	   r0 = bfind4r(broot)
11	  continue
	  if (abs(r0) .le. 1.e-6*abs(fmom0(5)) .and. ivalid .eq. 1 .and. f1 .gt. 0. .and. f2 .gt. 0.
     &      .and. A2 .gt. 0. .and. A1 .le. omax2) then
	   Bg = broot
	   call bcalc(Ag,Bg,fg)
	   go to 9
	  end if
	 end if
	 bprev = b
	 rprev = r
	 dprev = d
	 iprev = ivalid
10	continue
	print*, 'bfind4: no admissible four-moment root (positive two-oscillator solid); returning Bg = -1'
	Bg = -1.
	Ag = 0.
	fg = 0.
9	continue
	return
	end

	function bfind4r(Bg)
C  Reduced four-moment residual R(Bg) = f1*A1**4 + f2*A2**4 - m_4 (see bfind4). The two-point quadrature of the
C  gas-subtracted moments m_0..m_3 is left in /bfind4c/ (A1 >= A2; ivalid = 0 when the nodes are complex, R is then 0).
	real fmom0(5),m(0:4)
	common /momcom/ ibtyp,ffind,zfind,z0,g0,d0,f0,fmom0
	common /bfind4c/ A1,A2,f1,f2,detH2,ivalid
	call bcalc(Ag,Bg,fg)
	m(0) = 1. - fg
	m(1) = fmom0(2) - fg*Ag
	m(2) = fmom0(3) - fg*(Ag**2 + 2.*Ag*Bg)
	m(3) = fmom0(4) - fg*(Ag**3 + 4.*Ag**2*Bg + 12.*Ag*Bg**2)
	m(4) = fmom0(5) - fg*(Ag**4 + 6.*Ag**3*Bg + 28.*Ag**2*Bg**2 + 120.*Ag*Bg**3)
	detH2 = m(0)*m(2) - m(1)**2
	c1 = (m(0)*m(3) - m(1)*m(2))/detH2
	c0 = (m(2)**2 - m(1)*m(3))/detH2
	disc = c1**2 + 4.*c0
	ivalid = 0
	bfind4r = 0.
	if (disc .lt. 0.) return
	ivalid = 1
	A1 = 0.5*(c1 + sqrt(disc))
	A2 = 0.5*(c1 - sqrt(disc))
	f1 = (m(1) - m(0)*A2)/(A1 - A2)
	f2 = m(0) - f1
	bfind4r = f1*A1**4 + f2*A2**4 - m(4)
	return
	end
