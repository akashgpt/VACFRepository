	subroutine bfindm(Bg,Ag,fg)
	include 'P1'
	include 'const.inc'
	logical check
        real x(1)
        real fmom0(5)
        common /momcom/ ibtyp,ffind,zfind,z0,g0,d0,f0,fmom0
	real fret(1)
	common /brres/ resret
c	ibtyp = 0

C  initial guess 

	if (Bg .lt. 0.) Bg = 0.01
	call bcalc(Ag,Bg,fg)

	x(1) = Bg

c        print '(a20,99e12.5)', 'bfindm initial guess',Ag,Bg,fg

        call broydn(x,1,check)
C  Residual of the match at the B actually returned, |F(B)|/z(f_match).  broydn's own residual (and its convergence test) can
C  belong to a rejected trial point when lnsrch resets x (see CHANGES); this is an extra evaluation only, x is not changed.
	call funcv(1,x,fret)
	resret = abs(fret(1))/zfind

        Bg = x(1)
        call bcalc(Ag,Bg,fg)

	return
	end

	function rtail()
C  |F|/z(f_match) of the tail match at the B returned by the last bfindm call (implicitly real: callers need no declaration).
	common /brres/ resret
	rtail = resret
	end
