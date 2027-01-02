c
c	First implemented in Potsdam, Feb, 1999
c	Last modified: Potsdam, Nov, 2001, by R. Wang
c
c	global parameters:
c	  nzmax: max. interface index;
c	  lmax: max. no of total homogeneous layers (lmax <= nzmax-2);
c	  nrmax: max. no of traces;
c	  nzsmax: max. no of source depth samples.
c
      integer nzmax,lmax,nrmax,nzsmax
      parameter(nzmax=1002,lmax=1000,nrmax=10001,nzsmax=402)
c
c     The taper cutoff k*a <= 7 and a >= .001*r bound x=k*r.
c     The Bessel expansion centers are spaced by 1/4 in x.
      integer, parameter :: maxbess=4*7000
c
c	earth gravity in cm/s^2
c
      double precision g0
c	data g0/0.982d+03/
      data g0/0.d0/
