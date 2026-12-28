! Fixed-form Fortran. See README.md for compilation and run modes.
! Two oppositely rotating polar species on a periodic square grid.
       program Mainprogram
       implicit real*8(a-h,o-z)
       real::rave,sub,subdens,crhoo,rhoin
       real::xmod,pi,den,mag,p1,p2,mag3
       integer::i,iseed,ic,n,j
       real::diffrho,diffp,alpha1_n,alpha1_p
       character(32) :: filename, mode
       integer(8) :: state_a,state_b,slots(0:31),key
       integer(8),parameter :: modulus_a=2147483563_8
       integer(8),parameter :: modulus_b=2147483399_8
       real::av0,al3,al2,al1,h1,h2,r1,r2,r3,r4,alpha1,Omega_op
       real::r5,r6,r7,r8, theta_diff,theta_sum, dS_local,S_op
       integer::itime,ntime,seed
       integer,parameter::L=512,L2=L*L
       real,parameter::beta=1.0,rho_c=0.5, nu_rho = 0.1
       real,dimension(1:L,1:L,2)::rho_p,arp,brp,Mfinaln,Mfinalp
       real,dimension(1:L,1:L,2)::arn,brn,rho_n
       real,dimension(1:L,1:L,2)::aynp,aypn,axnp,axpn,rho
       real,dimension(1:L,1:L)::thetah,theta1,theta2,curlr,Mfinal
       real,dimension(1:L,1:L)::thetapn,mag2,thetapp,theta,delrho
       real,dimension(1:L,1:L)::thetapt
       real::rxxn,ryyn,rxn,arxn,bryn,addn1,addn2,addrhon,polyn,bryp,
     1  ryn,axxn,ayyn,bxxn,byyn,ayn,bxn,axn,byn,polxn,polxp,polyp
       real::rxxp,ryyp,rxp,ryp,ayyp,bxxp,byyp,ayp,bxp,byp,arxp,polxt,
     1  addp1,addp2,addrhop,axxp,sumrp,sumrn,magn,magp,dOmega_local
       real,dimension(2,1:L,1:L,2)::xn,xp,x,y
       integer,dimension(0:L)::p,m
       real::dt,dx,dx2,dxx,sumrho,meanrho,polyt
       integer::ens,Ne,old=1,new=2,t2
       integer::npro1=0,npro2=0,npro3=0,npro4=0
       real::arg,sumcos,sumsin,sumxmod
       integer::a,b,a1,b1,a2,b2,a12,b12
       real::alpha2,beta1,alpha
        real:: start, finish
        call cpu_time(start)
       al4=0.7
       om=0.1
       al1=0.36*beta
       al2=0.12*beta
       al3=0.12*beta
       diffrho=1.0
       diffp=1.0
       alpha2=3
       beta1=beta/2
       n=2
! Initialize the two modular sequences and shuffle table.
       iseed=-337211
       state_a=abs(iseed)
       state_b=state_a
       do i=39,0,-1
          state_a=mod(40014_8*state_a,modulus_a)
          if(i<32) slots(i)=state_a
       enddo
       key=slots(0)
       Ne=1
       rave=0.375
       dt=0.001
       dx=1.0
        dx2=2*dx!!as dx=dy
        dxx=dx**2!!!dx**2=dy**2
        ntime=1000000
        ngap=ntime/100
        pi=2*asin(1.0)
       call get_command_argument(1,mode)
       select case(trim(mode))
       case ('--test')
          ntime=10
          ngap=5
       case ('--full')
          continue
       case default
          print *, 'Choose --test (10 steps) or --full (1000000 steps)'
          stop 1
       end select
       if(ngap<1) error stop "Invalid output interval"
! Pre-existing outputs are protected by STATUS='NEW'.
       open(51,file="Time.dat",status="new",action="write")
! Periodic index tables and random initial conditions
        do i=1,L
          p(i)=i+1
          if(i.eq.L) p(i)=1
          m(i)=i-1
          if(i.eq.1) m(i)=L
        enddo!!!!!ending i loop
        do ens=1,Ne
        subp=0.0
        subn=0.0
        do j=1,L
        do i=1,L
        denp=0.05*(0.5-sample())
        denn=0.05*(0.5-sample())
        rho_p(i,j,old)=rave+denp
        rho_n(i,j,old)=rave+denn
        subp=subp+denp
        subn=subn+denn
        enddo!!!!!ending i loop
        enddo!!!!!ending j loop
        subp=subp/L2
        subn=subn/L2
        subdensp=0.0
        subdensn=0.0
        do j=1,L
        do i=1,L
        rho_p(i,j,old)=rho_p(i,j,old)-subp
        subdensp=subdensp+rho_p(i,j,old)
         rho_n(i,j,old)=rho_n(i,j,old)-subn
        subdensn=subdensn+rho_n(i,j,old)
        enddo
        enddo
        subdensp=subdensp/L2
        subdensn=subdensn/L2
        do ic=1,n!!!ic is the corrdinate index
        subpp=0.0
        subnn=0.0
        do j=1,L
        do i=1,L
        xn(ic,i,j,old)=0.2*(0.5-sample())
        xp(ic,i,j,old)=0.2*(0.5-sample())
        subpp=subpp+xp(ic,i,j,old)
        subnn=subnn+xn(ic,i,j,old)
        enddo!!!!ending j loop
        enddo!!!!ending i loop
        subnn=subnn/L2
        subpp=subpp/L2
        do j=1,L
        do i=1,L
        xn(ic,i,j,old)=xn(ic,i,j,old)-subnn
        xp(ic,i,j,old)=xp(ic,i,j,old)-subpp
        enddo!!!!ending j loop
        enddo!!!!ending i loop
        enddo!!!!ending ic loop
! Explicit Euler time stepping
        do itime=1,ntime
        numn=0
        nump=0
        sumrhon=0
        sumrhop=0
          if(mod(itime,ngap)==0)then
             npro1=npro1+1
             write(filename,'("rp.",i0)') npro1
             open(38,file=filename,status="new",action="write")
             write(filename,'("hp.",i0)') npro1
             open(39,file=filename,status="new",action="write")
             write(filename,'("cr.",i0)') npro1
             open(41,file=filename,status="new",action="write")
          endif
        do j=1,L
        do i=1,L
        arp(i,j,old)=xp(1,i,j,old)*rho_p(i,j,old)
        brp(i,j,old)=xp(2,i,j,old)*rho_p(i,j,old)
        arn(i,j,old)=xn(1,i,j,old)*rho_n(i,j,old)
        brn(i,j,old)=xn(2,i,j,old)*rho_n(i,j,old)
        axpn(i,j,old)=rho_p(i,j,old)*xn(1,i,j,old)
        axnp(i,j,old)=rho_n(i,j,old)*xp(1,i,j,old)
        aypn(i,j,old)=rho_p(i,j,old)*xn(2,i,j,old)
        aynp(i,j,old)=rho_n(i,j,old)*xp(2,i,j,old)
        rho(i,j,old)=rho_n(i,j,old)+rho_p(i,j,old)
        enddo!!!!ending j loop
        enddo!!!!ending i loop
         sumrp=0.0
          sumrn=0.0
        do j=1,L
        do i=1,L
         alpha1=(rho(i,j,old)/rho_c)-1
        arxp=(arp(p(i),j,old)-arp(m(i),j,old))/dx2
        bryp=(brp(i,p(j),old)-brp(i,m(j),old))/dx2
        arxn=(arn(p(i),j,old)-arn(m(i),j,old))/dx2
        bryn=(brn(i,p(j),old)-brn(i,m(j),old))/dx2
       rxp=(rho_p(p(i),j,old)-rho_p(m(i),j,old))/dx2
       rxn=(rho_n(p(i),j,old)-rho_n(m(i),j,old))/dx2
       ryp=(rho_p(i,p(j),old)-rho_p(i,m(j),old))/dx2
       ryn=(rho_n(i,p(j),old)-rho_n(i,m(j),old))/dx2
        rxxp=(rho_p(p(i),j,old)-2*rho_p(i,j,old)+rho_p(m(i),j,old))/dxx
        rxxn=(rho_n(p(i),j,old)-2*rho_n(i,j,old)+rho_n(m(i),j,old))/dxx
        ryyp=(rho_p(i,p(j),old)-2*rho_p(i,j,old)+rho_p(i,m(j),old))/dxx
        ryyn=(rho_n(i,p(j),old)-2*rho_n(i,j,old)+rho_n(i,m(j),old))/dxx
        axxn=(xn(1,p(i),j,old)-2*xn(1,i,j,old)+xn(1,m(i),j,old))/dxx
        ayyn=(xn(1,i,p(j),old)-2*xn(1,i,j,old)+xn(1,i,m(j),old))/dxx
        bxxn=(xn(2,p(i),j,old)-2*xn(2,i,j,old)+xn(2,m(i),j,old))/dxx
        byyn=(xn(2,i,p(j),old)-2*xn(2,i,j,old)+xn(2,i,m(j),old))/dxx
        axxp=(xp(1,p(i),j,old)-2*xp(1,i,j,old)+xp(1,m(i),j,old))/dxx
        ayyp=(xp(1,i,p(j),old)-2*xp(1,i,j,old)+xp(1,i,m(j),old))/dxx
        bxxp=(xp(2,p(i),j,old)-2*xp(2,i,j,old)+xp(2,m(i),j,old))/dxx
        byyp=(xp(2,i,p(j),old)-2*xp(2,i,j,old)+xp(2,i,m(j),old))/dxx
        axn=(xn(1,p(i),j,old)-xn(1,m(i),j,old))/dx2
        ayn=(xn(1,i,p(j),old)-xn(1,i,m(j),old))/dx2
        bxn=(xn(2,p(i),j,old)-xn(2,m(i),j,old))/dx2
        byn=(xn(2,i,p(j),old)-xn(2,i,m(j),old))/dx2
        axp=(xp(1,p(i),j,old)-xp(1,m(i),j,old))/dx2
        ayp=(xp(1,i,p(j),old)-xp(1,i,m(j),old))/dx2
        bxp=(xp(2,p(i),j,old)-xp(2,m(i),j,old))/dx2
        byp=(xp(2,i,p(j),old)-xp(2,i,m(j),old))/dx2
        rhoin=(rave)**(-1.0)
        pn1=xn(1,i,j,old)
        pp1=xp(1,i,j,old)
        pn2=xn(2,i,j,old)
        pp2=xp(2,i,j,old)
        addp1=-beta1*0.5*rhoin*(rxp)
     1        -al1*((ayp)*pp2+(axp)*pp1)
     1        +al2*((axp)*pp1+(byp)*pp1)-pp2*om
     1        +al3*((axp)*pp1+(bxp)*pp2)+diffp*(axxp+ayyp)
     1        +al4*rho_p(i,j,old)*pn1
         addn1=-beta1*0.5*rhoin*(rxn)+diffp*(axxn+ayyn)
     1        -al1*((ayn)*pn2+(axn)*pn1)
     1        +al2*((axn)*pn1+(byn)*pn1)+pn2*om
     1        +al3*((axn)*pn1+(bxn)*pn2)
     1        +al4*rho_n(i,j,old)*pp1
        addp2=-beta1*0.5*rhoin*(ryp)+diffp*(bxxp+byyp)
     1        -al1*((bxp)*pp1+(byp)*pp2)
     1        +al2*((axp)*pp2+(byp)*pp2)+pp1*om
     1        +al3*((ayp)*pp1+(byp)*pp2)
     1        +al4*rho_p(i,j,old)*pn2
        addn2=-beta1*0.5*rhoin*(ryn)+diffp*(bxxn+byyn)
     1        -al1*((bxn)*pn1+(byn)*pn2)
     1        +al2*((axn)*pn2+(byn)*pn2)-pn1*om
     1        +al3*((ayn)*pn1+(byn)*pn2)
     1        +al4*rho_n(i,j,old)*pp2
        addrhon=-beta*(arxn+bryn) +nu_rho*(rxxn+ryyn)
        addrhop=-beta*(arxp+bryp) + nu_rho*(rxxp+ryyp)
        v_sum_x = xp(1,i,j,old) + xn(1,i,j,old)
        v_sum_y = xp(2,i,j,old) + xn(2,i,j,old)
        xmod = (v_sum_x**2) + (v_sum_y**2)
        ymod = xmod
        xp(1,i,j,new)=xp(1,i,j,old)+dt
     1 *(alpha1-alpha2*xmod)
     1 *xp(1,i,j,old)
     1 +dt*addp1
        xn(1,i,j,new)=xn(1,i,j,old)+dt
     1 *(alpha1-alpha2*xmod)
     1 *xn(1,i,j,old)
     1 +dt*addn1
        xp(2,i,j,new)=xp(2,i,j,old)+dt
     1 *(alpha1-alpha2*ymod)
     1 *xp(2,i,j,old)
     1 +dt*addp2
       xn(2,i,j,new)=xn(2,i,j,old)+dt
     1 *(alpha1-alpha2*ymod)
     1 *xn(2,i,j,old)
     1 +dt*addn2
        magn=sqrt(xn(1,i,j,new)**2
     1  +xn(2,i,j,new)**2)
        magp=sqrt(xp(1,i,j,new)**2
     1  +xp(2,i,j,new)**2)
        Mfinaln(i,j,new)=magn
        Mfinalp(i,j,new)=magp
        polxt=xn(1,i,j,new)+xp(1,i,j,new)
        polxp=xp(1,i,j,new)
        polxn=xn(1,i,j,new)
        polyt=xn(2,i,j,new)+xp(2,i,j,new)
        polyp=xp(2,i,j,new)
        polyn=xn(2,i,j,new)
        thetapt(i,j)=atan2(polyt,polxt)
        if (thetapt(i,j).lt.0.0) thetapt(i,j)=thetapt(i,j)+2.0*pi
        thetapn(i,j)=atan2(polyn,polxn)
        if (thetapn(i,j).lt.0.0) thetapn(i,j)=thetapn(i,j)+2.0*pi
        thetapp(i,j)=atan2(polyp,polxp)
        if (thetapp(i,j).lt.0.0) thetapp(i,j)=thetapp(i,j)+2.0*pi
        rho_p(i,j,new)=rho_p(i,j,old)+dt*addrhop
        rho_n(i,j,new)=rho_n(i,j,old)+dt*addrhon
        sumrp=sumrp+rho_p(i,j,new)
        sumrn=sumrn+rho_n(i,j,new)
        delrho(i,j)=rho_p(i,j,new)-rho_n(i,j,new)
        sumrhop=sumrhop+rho_p(i,j,new)
         sumrhon=sumrhon+rho_n(i,j,new)
         Mfinal(i,j)=Mfinalp(i,j,new)- Mfinaln(i,j,new)
         enddo
         enddo
        do j=1,L
        do i=1,L
          bx = ( (xp(2,p(i),j,new) + xn(2,p(i),j,new))-
     1      (xp(2,m(i),j,new) + xn(2,m(i),j,new)) )/dx2
          ay = ( (xp(1,i,p(j),new) + xn(1,i,p(j),new))-
     1     (xp(1,i,m(j),new) + xn(1,i,m(j),new)) )/dx2
           curlr(i,j) = bx - ay
        enddo
        enddo
        do j=1,L
        do i=1,L
          if(ens==1 .and. mod(itime,ngap)==0)then
          write(38,*)i,j,delrho(i,j)
          write(41,*)i,j,curlr(i,j)
          write(39,*)i,j,Mfinal(i,j),thetapt(i,j)
          endif
        enddo
        if(ens==1 .and. mod(itime,ngap)==0)then
          write(38,*)""
          write(39,*)""
          write(41,*)""
        endif
        enddo
        if(mod(itime,ngap)==0)then
           close(38)
           close(39)
           close(41)
        endif
        sumrp = sumrp / L2
        sumrn = sumrn / L2
        t2=old
        old=new
        new=t2
        enddo!!!!ending itime loop
        enddo!!!!!ending ensemble loop
        call cpu_time(finish)
        write(51,*) finish-start
        close(51)

       contains
! Equivalent initialization stream computed by direct 64-bit modular
! arithmetic. Retain single-precision rounding of the original scale.
       real(8) function sample()
       implicit none
       integer :: index
       real(8),parameter :: scale=1.0/2147483563
       state_a=mod(state_a*40014_8,modulus_a)
       state_b=mod(state_b*40692_8,modulus_b)
       index=int(key/(1_8+(modulus_a-1)/32))
       key=1+modulo(slots(index)-state_b-1,modulus_a-1)
       slots(index)=state_a
       sample=min(real(1.0-1.2e-7,8),key*scale)
       end function sample
       end program Mainprogram
