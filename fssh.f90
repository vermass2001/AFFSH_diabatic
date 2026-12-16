Module fssh
implicit none
real*8, parameter :: clight = 2.99792458D10,av=6.0221367D23,hbar=1.05457266D-34
real*8, parameter :: kb = 1.3806503d-23,au2kg=9.10938291d-31
complex*16, parameter :: iota = (0.d0,1.d0)
real*8 pi,wave_to_J,J_to_wave

!! Potential
integer nquant,ncl_site
real*8 g_coup,epsilon
real*8 energy_init
real*8 V_exothermicity,Vc,omg_B,gamma_B,temperature
real*8 beta,gamma_D,lambda_B,V_reorg,V_barrier
real*8 omg_c,omg_scaled
real*8 s01,s02,x_cr
real*8,allocatable :: mass(:),omg(:),ck(:)

!! Input/Output
real*8 cnt_frust,cnt_collapse,cnt_init,cnt_term
real*8,allocatable :: pop(:,:),pop_surf(:,:),pop_amp(:,:)
complex*16,allocatable :: rho(:,:,:)

!! Classical
integer nclass,idistribution
real*8,allocatable :: x(:),v(:),acc(:)
real*8,allocatable :: x_old(:),v_old(:),acc_old(:),x_hop(:)
real*8 tim_hop
integer iforward,flag_terminate,flag_frust,flag_reactant,flag_hop,flag_ortho
complex*16,allocatable :: delr(:,:,:),delp(:,:,:),delacc(:,:,:)
complex*16,allocatable :: delr_old(:,:,:),delp_old(:,:,:)
!! Quantum
integer state,nbasis,state_tentative
integer state_old
real*8,allocatable :: si_adiab(:,:),V_k(:),d_ij(:,:,:),vdotd(:,:),V_k_old(:)
real*8,allocatable ::Hamil_site(:,:),Hamil_diab(:,:),delH_dels(:,:,:),delH_dels_ad(:,:,:)
real*8,allocatable :: pot(:,:),force(:,:,:),force_old(:,:,:),delF(:,:,:)
complex*16,allocatable :: ci(:),ci_old(:),sigma(:,:)
real*8,allocatable :: si_adiab_prev(:,:)
complex*16,allocatable :: mat(:,:),mat_adiab(:,:)
real*8,allocatable :: hop_prob(:),W_overlap(:,:),hop_prob_net(:)
integer nb_vib,n_dvr
real*8,allocatable ::si_sho(:,:,:),sho_overlap(:,:,:,:),q_exp(:,:,:)
real*8,allocatable ::qsq_exp(:,:,:)
real*8,allocatable ::en_sho(:,:),fc_init(:)
real*8,allocatable ::Hamil_diab_0(:,:)
real*8, allocatable :: pop_avg(:,:)
real*8, allocatable :: state_avg(:,:)
real*8, allocatable :: energy_avg(:)
!! Evolution
integer n_traj,nsteps,nsteps_eq,nstep_write,iwrite,nstep_avg
real*8 dtc,total_time,curr_time,traj_num,tim_eq
real*8 energy,pot_en,kin_en,tot_en,energy_old,energy_cutoff
real*8 ensq_avg,en_avg
integer nst_av
integer ihop,icollapse,iterminate,ifriction,iaverage
real*8 prob_tun,kt

!! Parallelization
integer iparallel,iflow,iproc,iwait,ifolder

!! Misc
integer nold,cnt_rate
real*8 tim_tot,tim_ev_cl,tim_diag,tim_cl,tim_rattle,tim_pbc,tim_LJ_tot,tim_solv_solv,tim_check,tim_check2
real*8 tim_T_jk
integer,allocatable:: seed(:)
real*8,allocatable:: work(:)
complex*16,allocatable:: cwork(:)
integer,allocatable:: iwork(:),isuppz(:)

contains


subroutine setup
  implicit none
  character st_ch
  integer i,size_seed,seed2(2)
  real*8 rnd,c_0,c_e
  !write(*,*) '1'
  pi=dacos(-1.d0)
  wave_to_J=2*pi*clight*hbar
  J_to_wave = 1/wave_to_J
  nold=0
  open(10,file="AFSSH.inp")
  read(10,*) iflow
  read(10,*) iproc
  read(10,*) iparallel
  read(10,*) iwait
  read(10,*) N_traj
  read(10,*) dtc
  read(10,*) total_time
  read(10,*) iwrite
  read(10,*) nstep_write
  read(10,*) nstep_avg
  read(10,*) idistribution
  read(10,*) flag_frust
  read(10,*) flag_ortho
  read(10,*) energy_cutoff
  read(10,*) nclass
  read(10,*) nquant
  read(10,*) n_dvr
  read(10,*) nb_vib
  read(10,*) V_exothermicity
  read(10,*) Vc
  read(10,*) omg_B
  read(10,*) lambda_B
  read(10,*) gamma_B
  read(10,*) temperature
  read(10,*) iforward
  read(10,*) icollapse
  read(10,*) ifriction
  read(10,*) seed2
  read(10,*) st_ch
  close(10)
  !----------------------------------------------------------

  if(st_ch.ne.'x') then
    write(6,*) "problem in reading input file"
    stop
  endif

  nbasis=nquant
  ncl_site=nclass

  energy_cutoff=energy_cutoff*wave_to_J
  temperature=temperature*wave_to_J/kb
  kt=kb*temperature
  Vc=Vc*wave_to_J
  V_exothermicity=V_exothermicity*wave_to_J
  omg_B=omg_B*2*pi*clight
  !write(222,*)omg_B
  gamma_B=gamma_B*2*pi*clight
  !V_barrier=V_barrier*wave_to_J
  !gamma_B=gamma_B*omg_B
  lambda_B=lambda_B*wave_to_J
  nsteps=nint(total_time/dtc)+1
  beta=1.d0/(kb*temperature)
  !mass = 1836.d0*au2kg
  !lambda_D=V_reorg/4.d0
  i=nsteps/nstep_avg+1
  allocate(pop(nquant,i),pop_surf(nquant,i),pop_amp(nquant,i))
  allocate(rho(nquant,nquant,i))
  allocate(x(nclass),v(nclass),acc(nclass))
  allocate(x_old(nclass),v_old(nclass),acc_old(nclass),x_hop(nclass))
  allocate(mass(nclass),omg(nclass),ck(nclass))
  allocate(delr(nquant,nquant,nclass),delp(nquant,nquant,nclass),delacc(nquant,nquant,nclass))
  allocate(delr_old(nquant,nquant,nclass),delp_old(nquant,nquant,nclass))
  allocate(si_adiab(nbasis,nquant),ci(nquant),V_k(nquant),V_k_old(nquant),sigma(nquant,nquant))
  allocate(Hamil_site(nbasis,nbasis),Hamil_diab(nbasis,nbasis),delH_dels(nbasis,nbasis,nclass),delH_dels_ad(nquant,nquant,nclass))
  allocate(pot(nquant,nquant),force(nquant,nquant,nclass),force_old(nquant,nquant,nclass),delf(nquant,nquant,nclass))
  allocate(mat(nbasis,nbasis),mat_adiab(nquant,nquant))
  allocate(d_ij(nquant,nquant,nclass),vdotd(nquant,nquant),hop_prob(nquant),W_overlap(nquant,nquant))
  allocate(hop_prob_net(nquant))
  allocate(ci_old(nquant),si_adiab_prev(nbasis,nquant))
  allocate(si_sho(n_dvr,nb_vib,2))
  allocate(sho_overlap(nb_vib,nb_vib,2,2))
  allocate(q_exp(nb_vib,nb_vib,2),qsq_exp(nb_vib,nb_vib,2))
  allocate(en_sho(nb_vib,2),fc_init(nb_vib))
  allocate(Hamil_diab_0(nbasis,nbasis))
  allocate(pop_avg(nsteps,nquant))
  allocate(state_avg(nsteps,nquant))
  allocate(energy_avg(nsteps))
  call random_seed(size=size_seed)
  allocate(seed(size_seed))
  do i=1,size_seed/2
    seed(i)=seed2(1)*(2*i+i*i-7)
  enddo
  do i=size_seed/2+1,size_seed
    seed(i)=seed2(2)*(i/2+34-i**3)
  enddo
  call random_seed(put=seed)
  call system_clock(count_rate=cnt_rate)
  !-----------------------------------------------------------------  

  if(iflow==2) then
    open(10,file="ifolder.inp")
    read(10,*) ifolder
    close(10)
    N_traj=N_traj/iparallel
    if(ifolder>1) then
      do i=1,(ifolder-1)*N_traj
        seed=seed+1
        !call init_cond
      enddo
      call random_seed(put=seed)
    endif
  else
    ifolder=1
  endif

  tim_tot=0.d0

end subroutine setup

subroutine main
  implicit none
  integer :: i
  real*8 :: t1,t2
  !write(*,*) '2'
  mass(1) = 1836.d0*au2kg
  !call setup
  call files(0)
  call cpu_time(t1)
 ! call hamiltonian(x,Hamil_diab,delH_dels)
  call initialize_averages
  !call plot_diabatic_hamiltonian
  do i = 1, N_traj
    traj_num = i
    call init_cond
    !new 1
    call hamiltonian(x,Hamil_diab,delH_dels)
    call compute_acceleration(state,delH_dels,acc)
    call run_trajectory
  enddo
  call write_average
  call plot_diabatic_hamiltonian
  call cpu_time(t2)
  tim_tot = tim_tot + (t2-t1)
  call files(1)

end subroutine main


subroutine files(flag)
  implicit none
  integer,intent(in)::flag

  if(flag==0) then
    open(10,file="output")
    open(11,file="output_cl")
    open(12,file="output_qm")
    open(13,file="output_hop")
    open(14,file="output_overlap")
    open(15,file="output_dec")

    open(100,file="pop.out")
    open(101,file="cnts.out")
  else
    write(10,*)
    write(10,*)"Total time=",tim_tot
    close(10);close(11);close(12);close(13);close(14);close(15)
    close(100);close(101)
  endif

end subroutine files

subroutine initialize_averages
  implicit none
  !write(*,*) '3'
  cnt_frust=0.d0
  cnt_collapse=0.d0
  cnt_init=0.d0
  cnt_term=0.d0
  pop_avg    = 0.d0
  state_avg  = 0.d0
  energy_avg = 0.d0
  rho=0.d0
  pop_amp=0.d0

end subroutine initialize_averages

subroutine init_cond
  implicit none
  integer i
  !real*8  :: kt
  real*8 sig_x,sig_p,rnd,ak,su
  real*8 energy_0
  omg = omg_B
  !open(999,file='debug.out',position='append')

  !write(999,*) 'OMG=',omg_B
  !write(999,*) 'G=',g_coup
  !write(999,*) 'X=',x
  !write(999,*) 'V=',v
  !write(999,*) 'lambda=', lambda_B
  !write(999,*) 'mass=', mass(1)
  !close(999)
  mass = 1836.d0*au2kg
  g_coup = dsqrt(0.5d0*lambda_B*mass(1)*omg_B**2)
  !write(222,*)'g=',g_coup
  !write(222,*)'mass=',mass(1)
  do i=1,nclass
    ak = beta
    sig_x = 1.d0/dsqrt(ak*mass(i)*omg(i)**2)
    sig_p = dsqrt(mass(i)/ak)
    call gaussian_random_number(rnd)
    x(i)=rnd*sig_x
    call gaussian_random_number(rnd)
    v(i)=(1.d0/mass(i)*(rnd*sig_p))

    !x(i)=(-g_coup/(mass(1)*omg_B**2))
    !call gaussian_random_number(rnd)
    !v(i) = dsqrt((2*3.5*kt)/mass(1))
  enddo
  x(1) = x(1)-g_coup/(mass(1)*omg_B**2)
  ci = 0
  ci(1) = 1
  state = 1
  ihop =1

end subroutine init_cond


subroutine hamiltonian(x,Hamil_diab,delH_dels)
  implicit none
  real*8, intent(in)  :: x(nclass)
  real*8, intent(out) :: Hamil_diab(nquant,nquant)
  real*8, intent(out) :: delH_dels(nquant,nquant,nclass)
  integer :: i
  real*8 :: H1
  real*8 :: dH1
  !write(*,*) '4'
  !mass = 1836.d0*au2kg
  !g_coup = dsqrt(0.5d0*lambda_B*mass(1)*omg_B**2)
  Hamil_site = 0.d0
  delH_dels = 0.d0
  Hamil_site(1,1) = 0.d0
  Hamil_site(2,2) = -350.d0
  Hamil_site(1,2)=30.1d0;Hamil_site(2,1)=Hamil_site(1,2)
  Hamil_site = Hamil_site*wave_to_J
  !x_cross = Hamil_site(2,2)/(2*g_coup)
  Hamil_diab = Hamil_site
  !delH_dels = 0.d0
  H1 = 0.5d0*mass(1)*omg_B**2*x(1)**2
  dH1 = mass(1)*omg_B**2*x(1)
  !open(777,file='hop_check.out',position='append')

  !write(777,*) 'x_cr=',x_cross
  !close(777)
  !open(999,file='debug.out',position='append')
  do i = 1,nquant
    Hamil_diab(i,i) = Hamil_diab(i,i) + H1
    delH_dels(i,i,1) = dH1
    !write(999,*) 'delH11=',delH_dels(1,1,1)
    !write(999,*) 'delH22=',delH_dels(2,2,1)
  enddo
  !close(999)
  Hamil_diab(1,1) = Hamil_diab(1,1) + g_coup*x(1)
  Hamil_diab(2,2) = Hamil_diab(2,2) - g_coup*x(1)
  delH_dels(1,1,1) = delH_dels(1,1,1) + g_coup
  delH_dels(2,2,1) = delH_dels(2,2,1) - g_coup

end subroutine hamiltonian
subroutine plot_diabatic_hamiltonian

  implicit none

  integer :: i
  integer, parameter :: npts = 2000

  real*8 :: xmin,xmax,dx
  real*8 :: x(nclass)

  real*8 :: Hamil_diab(nquant,nquant)
  real*8 :: delH_dels(nquant,nquant,nclass)

  xmin = -5.d-11
  xmax =  5.d-11

  dx = (xmax-xmin)/dble(npts-1)

  !open(102,file='diabatic_hamiltonian.out')

  !write(102,*) '# x  H11  H22  H12  H22-H11'

  do i=1,npts

     x(1) = xmin + dble(i-1)*dx

     call hamiltonian(x,Hamil_diab,delH_dels)

     !write(102,'(5E20.10)')x(1),Hamil_diab(1,1)/wave_to_J, Hamil_diab(2,2)/wave_to_J,Hamil_diab(1,2)/wave_to_J, (Hamil_diab(2,2)-Hamil_diab(1,1))/wave_to_J

  enddo

  !close(102)

end subroutine plot_diabatic_hamiltonian
  
subroutine compute_acceleration(state,delH_dels,acc)
  implicit none
  integer, intent(in) :: state
  !real*8, intent(in)  :: delH_dels(nquant,nquant,nclass)
  real*8, intent(out) :: acc(nclass)
  integer :: i
  real*8 :: Hamil_diab(nquant,nquant)
  real*8 :: delH_dels(nquant,nquant,nclass)
  !write(*,*)'6'
  !call hamiltonian(x,Hamil_diab,delH_dels)
  !open(999,file='debug.out',position='append')

  !write(999,*) 'state=',state
  !write(999,*) 'mass=',mass(1)
  !write(999,*) 'delh=',delH_dels(state,state,1)
  !lose(999)

  do i=1,nclass
     acc(i) = (-1.d0/mass(i))*delH_dels(state,state,i)
  enddo
end subroutine compute_acceleration
 
subroutine evolve_classical(dt)
  !! Velocity Verlet
  implicit none
  integer i
  real*8,intent(in) :: dt
  real*8 gama_dt,c0,c1,c2
  real*8 delta_r(nclass),delta_v(nclass),acc_sav(nclass)
  real*8 t1,t2
  real*8 :: acc_new(nclass),acc_old(nclass)
  !call cpu_time(t1)
  !write(*,*) '7'
  !open(999,file='debug.out',position='append')

  !write(999,*) 'acc=',acc
  !close(999)
  acc_old = acc
  energy_old = energy
  if(ifriction==0) then
    !! Step 1
    x=x+v*dt+0.5*acc*dt*dt
    v=v+0.5*acc*dt
    call hamiltonian(x,Hamil_diab,delH_dels)
    call compute_acceleration(state,delH_dels,acc_new)
    v=v+0.5*dt*acc_new
  endif
  if(ifriction==1) then
    gama_dt=gamma_B*dt
    c0=dexp(-gama_dt)
    c1=1.d0/gama_dt*(1.d0-c0)
    c2=1.d0/gama_dt*(1.d0-c1)
     call stochastic_force(delta_r,delta_v,dt)
     x=x+c1*dt*v+c2*dt*dt*acc+delta_r
     call hamiltonian(x,Hamil_diab,delH_dels)
     call compute_acceleration(state,delH_dels,acc_new)
     v=c0*v+(c1-c2)*dt*acc_old+c2*dt*acc_new+delta_v
     !write(*,*)gama_dt,temperature
  endif
  acc = acc_new
  call cpu_time(t2);tim_ev_cl=tim_ev_cl+t2-t1

end subroutine evolve_classical
 
subroutine compute_energy(state,v,Hamil_diab,pot_en,kin_en,tot_en)
  implicit none
  integer, intent(in) :: state
  real*8, intent(in) :: v(nclass)
  real*8, intent(in) :: Hamil_diab(nquant,nquant)
  real*8, intent(out) :: pot_en
  real*8, intent(out) :: kin_en
  real*8, intent(out) :: tot_en
  integer :: i
  !real*8 :: Hamil_diab(nquant,nquant)
  !real*8 :: delH_dels(nquant,nquant,nclass)
  !write(*,*)'8'
  !call hamiltonian(x,Hamil_diab,delH_dels)
  pot_en = Hamil_diab(state,state)
  kin_en = 0.d0
  do i=1,nclass
     kin_en = kin_en + 0.5d0*mass(i)*v(i)*v(i)
  enddo
  tot_en = pot_en + kin_en
  !open(999,file='debug.out',position='append')
  !write(999,*) 'total energy',tot_en
  !close(999)
end subroutine compute_energy
subroutine compute_mat_diab(Hamil_diab,mat)
  implicit none
  complex*16, intent(out) :: mat(nquant,nquant)
  real*8, intent(in) :: Hamil_diab(nquant,nquant)
  integer :: i,j
  complex*16 :: eye

  eye = (0.d0,1.d0)
  do i=1,nquant
    do j=1,nquant
      mat(i,j) = -eye*Hamil_diab(i,j)/hbar
    enddo
  enddo
end subroutine compute_mat_diab
subroutine rk4(ci,Hamil_diab,dtq)
  implicit none
  real*8, intent(in) :: dtq
  real*8, intent(in) :: Hamil_diab(nquant,nquant)
  complex*16, intent(inout) :: ci(nquant)
  complex*16 :: mat(nquant,nquant)
  complex*16 :: k1(nquant)
  complex*16 :: k2(nquant)
  complex*16 :: k3(nquant)
  complex*16 :: k4(nquant)
  complex*16 :: ctmp(nquant)
  real*8 :: norm
  !open(999,file='debug.out',position='append')
  
  !write(999,*) 'ENTER RK4'
  
  !write(999,*) 'CI=',ci
  
  !write(999,*) 'H=',Hamil_diab

  call compute_mat_diab(Hamil_diab,mat)
  !write(999,*) 'MAT=',mat
  k1 = matmul(mat,ci)
  !write(999,*) 'K1=',k1
  ctmp = ci + 0.5d0*dtq*k1
  !write(*,*) k1
  k2 = matmul(mat,ctmp)
  ctmp = ci + 0.5d0*dtq*k2
  k3 = matmul(mat,ctmp)
  ctmp = ci + dtq*k3
  k4 = matmul(mat,ctmp)
  ci = ci + dtq*(k1 + 2.d0*k2 + 2.d0*k3 + k4)/6.d0
  norm = sqrt(sum(abs(ci)**2))
  !write(*,*) 'norm=',norm
  if(norm > 1.d-14) then
     !ci = ci/norm
  endif
  !close(999)
end subroutine rk4
subroutine compute_hop_prob(ci,Hamil_diab,state,dtq,hop_prob)
  implicit none
  integer, intent(in) :: state
  real*8, intent(in) :: dtq
  real*8, intent(in) :: Hamil_diab(nquant,nquant)
  complex*16, intent(in) :: ci(nquant)
  real*8, intent(out) :: hop_prob(nquant)
  integer :: i
  complex*16 :: rhoij
  real*8 :: denom
  real*8 :: gij

  hop_prob = 0.d0
  denom = max(abs(ci(state))**2,1.d-14)
  !open(999,file='debug.out',position='append')
  do i=1,nquant
     if(i /= state) then
        rhoij = ci(i)*dconjg(ci(state))
        gij = 2.d0*dimag(rhoij*Hamil_diab(i,state))
        gij =-(gij*dtq/(hbar*denom))
        !write(999,*)'rhoij=',rhoij
        !write(999,*)'imaginary=',(dimag(rhoij*Hamil_diab(i,state)))
        !write(999,*) 'Hopping prob=', gij
        if(gij < 0.d0) gij = 0.d0
          hop_prob(i) = gij
          !write(555,*)hop_prob(2)
      endif
  enddo
  !close(999)
end subroutine compute_hop_prob

subroutine check_hop(hop_prob,state,state_new,flag_hop)
  implicit none
  integer, intent(in) :: state
  integer, intent(out) :: state_new
  integer, intent(out) :: flag_hop
  real*8, intent(in) :: hop_prob(nquant)
  integer :: i
  real*8 :: rnd
  real*8 :: cumulative
  flag_hop = 0
  state_new = state
  call random_number(rnd)
  cumulative = 0.d0
  do i=1,nquant
     if(i==state) cycle
        cumulative = cumulative + hop_prob(i)
        if(rnd < cumulative) then 
           state_new = i
           flag_hop = 1
       
        exit
     endif
  enddo

end subroutine check_hop
subroutine velocity_adjust(state_old,state_new,v,Hamil_diab,hop_allowed,delH_dels)

  implicit none
  integer, intent(in) :: state_old
  integer, intent(in) :: state_new
  integer, intent(out) :: hop_allowed
  real*8, intent(inout) :: v(nclass)
  real*8, intent(in) :: Hamil_diab(nquant,nquant)
  real*8, intent(in) :: delH_dels(nquant,nquant,nclass)
  integer :: i
  real*8 :: KE,F1,F2,x_cross,dx
  real*8 :: deltaE,deltaE1
  real*8 :: KE_new
  real*8 :: scale

  KE = 0.d0

  do i=1,nclass
     KE = KE + 0.5d0*mass(i)*v(i)*v(i)
  enddo
  x_cross = Hamil_site(2,2)/(2*g_coup)
  dx = 1.d-11
  !write(888,*)x_cross
  deltaE = Hamil_diab(state_new,state_new) - Hamil_diab(state_old,state_old)
  KE_new = KE - deltaE
  deltaE1 = Hamil_diab(2,2)-Hamil_diab(1,1)
  F1 = -delH_dels(1,1,1)
  F2 = -delH_dels(2,2,1)
  !open(999,file='debug.out',position='append')
  !write(999,*) 'STATE OLD=',state_old
  !write(999,*) 'STATE NEW=',state_new
  !write(999,*) 'KE=',KE
  !write(999,*) 'DELTAE=',deltaE
  !write(999,*) 'KE_NEW=',KE_new
  !write(999,*) 'h22-h11',deltaE1
  if(KE < 1.d-35) then
     hop_allowed = 0
     write(999,*) 'KE TOO SMALL'
     return
  endif
  if (KE_new < 0.d0) then
    !if (abs(x(1)-x_cross) < dx) then
        !hop_allowed = 1
        !write(999,*) 'FRUSTRATED HOP ALLOWED'
        !write(999,*) x(1), abs(x(1)-x_cross)
        !return
    !endif
    hop_allowed = 0
    cnt_frust=cnt_frust+1.d0
   ! write(999,*) 'FRUSTRATED HOP'
    if (v(1)*F2 < 0.d0) then
        v(1) = -v(1)
        !write(999,*) 'MOMENTUM REVERSED'
    endif
    return
  endif
  scale = sqrt(KE_new/KE)
  v = v*scale
  hop_allowed = 1
  !write(999,*) 'HOP ACCEPTED'
  !write(999,*) 'SCALE=',scale
  !close(999)

end subroutine velocity_adjust
subroutine velocity_adjust2(state_old,state_new,v,Hamil_diab,hop_allowed)
  implicit none
  integer,intent(in) :: state_old
  integer, intent(in) :: state_new
  integer, intent(out) :: hop_allowed
  real*8, intent(inout) :: v(nclass)
  real*8, intent(in) :: Hamil_diab(nquant,nquant)
  integer :: i
  real*8 :: KE
  real*8 :: deltaE
  real*8 :: KE_new
  real*8 :: scale
  KE = 0.d0
  do i=1,nclass
    KE = KE + 0.5d0*mass(i)*v(i)*v(i)
  enddo
  deltaE = Hamil_diab(state_new,state_new) - Hamil_diab(state_old,state_old)
  KE_new = KE - deltaE
  !open(999,file='debug.out',position='append')
  !write(999,*)'KE=',KE
  !write(999,*) 'DeltaE=',deltaE
  !write(999,*) 'KE_NEW=',KE_new

  if(KE_new < 0.d0) then
    hop_allowed = 0
    !write(999,*) 'hop allowed = 0'
    return
  endif
  scale = sqrt(KE_new/KE)
  v = v*scale
  hop_allowed = 1
  !write(999,*) 'hop allowed = 1'
  !close(999)
end subroutine velocity_adjust2
subroutine velocity_adjust1(state_old,state_new,v,Hamil_diab,hop_allowed)
  implicit none
  integer, intent(in) :: state_old
  integer, intent(in) :: state_new
  integer, intent(out) :: hop_allowed
  real*8, intent(inout) :: v(nclass)
  real*8, intent(in) :: Hamil_diab(nquant,nquant)
  integer :: i
  real*8 :: KE
  real*8 :: deltaE
  real*8 :: KE_new
  real*8 :: scale
  KE = 0.d0
  do i=1,nclass
    KE = KE + 0.5d0*mass(i)*v(i)*v(i)
    !open(999,file='debug.out',position='append')
    !write(999,*) 'V=',v(i)
  enddo
  deltaE = Hamil_diab(state_new,state_new) - Hamil_diab(state_old,state_old)
  KE_new = KE - deltaE
  !write(999,*)'KE=',KE
  !write(999,*) 'DeltaE=',deltaE
  !write(999,*) 'KE_NEW=',KE_new
  !close(999)

  hop_allowed = 1
end subroutine velocity_adjust1
subroutine apply_collapse(ci,state,dtc)
  implicit none
  complex*16, intent(inout) :: ci(nquant)
  integer, intent(in) :: state
  real*8, intent(in) :: dtc

  real*8 :: rnd, tau_fs, prob


   tau_fs = 185.61d-15  ! 500 fs

! ---- collapse probability ----
  prob = dtc / tau_fs
  if (prob > 1.d0) prob = 1.d0

! ---- random number ----
  call random_number(rnd)

! ---- collapse decision ----
  !open(999,file='debug.out',position='append')
  if (rnd < prob) then
    ci = (0.d0, 0.d0)
    ci(state) = 1.d0
    cnt_collapse=cnt_collapse+1
    !write(999,*)'ci after collapse=',ci
  endif
  !close(999)
end subroutine apply_collapse
subroutine stochastic_force(delr,delv,dt)
  !! stoachastic forces for langevin equation
  !! Not used for the Holstein model results 
  implicit none
  real*8,intent(in)::dt
  real*8,intent(out) :: delr(nclass),delv(nclass)!f(nclass)
  integer i
  real*8 rnd1,rnd2,sig_r,sig_v,sig_rv,gdt

  gdt=gamma_B*dt

  do i=1,nclass

    sig_r=dt*dsqrt(kb*temperature/mass(i)*1.d0/gdt*(2-1.d0/gdt*(3-4*dexp(-gdt)+dexp(-2*gdt))))
    sig_v=dsqrt(kb*temperature/mass(i)*(1-dexp(-2*gdt)))
    sig_rv=(dt*kb*temperature/mass(i)* 1.d0/gdt*(1-dexp(-gdt))**2)/(sig_r*sig_v)  !! correlation coeffecient

    call gaussian_random_number(rnd1)
    call gaussian_random_number(rnd2)
    delr(i)=sig_r*rnd1
    delv(i)=sig_v*(sig_rv*rnd1+dsqrt(1-sig_rv**2)*rnd2)
  enddo

  !delr=delr-sum(delr)/dfloat(nclass)
  !delv=delv-sum(delv)/dfloat(nclass)

end subroutine stochastic_force
subroutine average_observables(step,tot_en)
  implicit none
  integer, intent(in) :: step
  real*8, intent(in) :: tot_en
  integer :: i
  

  !call compute_energy(state,v,Hamil_diab,pot_en,kin_en,tot_en)
  do i=1,nquant
     pop_avg(step,i) = pop_avg(step,i) + abs(ci(i))**2

  enddo
  state_avg(step,state) = state_avg(step,state) + 1.d0
  energy_avg(step) = energy_avg(step) + tot_en
  !open(999,file='debug.out',position='append')
  !write(999,*) 'population=',pop_avg
  !write(999,*) 'state_avg=',state_avg
  !write(999,*) 'energy=',energy_avg
  !close(999)
  
end subroutine average_observables
subroutine write_output(n,nflag)
  !! nflag=0: Writes various variables as a function of time
  !! nflag=1: writes minimal useful information at the start and end of
  !trajectory
  implicit none
  integer,intent(in)::nflag,n
  integer i
  real*8 t1,t2
  real*8 phase

  !call cpu_time(t1)

  if(nflag==0) then
    if(iwrite==1) then
      if(mod(n,nstep_write)==1.or.nstep_write==1) then
        write(10,'(4es17.7,i5)')curr_time*1.d15,energy/wave_to_J,sum(cdabs(ci)**2),temperature,state
        write(11,'(es15.5$)')curr_time*1.d15
        write(12,'(5f15.5)')curr_time*1.d15,cdabs(ci(1:2))**2,datan2(dimag(ci(1:2)),real(ci(1:2)))*180/pi
      endif
    endif
  endif

  if(nflag==1) then
    if(iwrite==0)then
      write(10,'(5es15.5)')traj_num,energy/wave_to_J,sum(cdabs(ci)**2),temperature
      write(11,*) traj_num
      write(11,'(es15.5$)')curr_time*1.d15
      do i=1,nclass
        write(11,'(2es15.5$)')x(i)*1.d10,v(i)
      enddo
      write(11,*)
      write(11,*)
    endif
    if(iwrite==1) then
      write(10,*)"traj num=",traj_num
      write(10,*)"standard deviation=",dsqrt((ensq_avg-en_avg**2/dfloat(nst_av))/dfloat(nst_av))/wave_to_J
      write(10,*)"ci**2=",sum(cdabs(ci)**2)
      write(10,*);write(10,*)
      write(11,*);write(11,*)
      write(12,*);write(12,*)
      write(13,*);write(13,*)
      write(14,*);write(14,*)
      write(15,*);write(15,*)
    endif
  endif
end subroutine write_output
subroutine write_average
  implicit none
  integer :: step
  integer :: i
  real*8 :: norm

  norm = 1.d0/dble(N_traj)
  open(100,file='pop.out')
  do step=1,nsteps,1000
     write(100,'(100es20.10)')step*dtc*1.d15, (pop_avg(step,i)*norm,i=1,nquant),(state_avg(step,i)*norm,i=1,nquant),energy_avg(step)*norm
  enddo
  close(100)
  write(101,*) Vc/wave_to_J,cnt_frust,cnt_collapse
end subroutine write_average

subroutine run_trajectory
  implicit none
  integer :: step,nflag,nqstep,iq
  integer :: state_new
  integer :: flag_hop
  integer :: hop_allowed
  real*8 :: Hamil_diab(nquant,nquant)
  real*8 :: delH_dels(nquant,nquant,nclass)
  real*8 :: hop_prob(nquant)
  real*8 :: time,dtq,diff
  logical :: hopped
  !cIall init_cond
  nqstep = 100
  dtq = dtc/dble(nqstep)
  !hopped = .false.
  do step=1,nsteps
    time = step*dtc
    flag_hop = 0
    !write(222,*)time*1.d15,x(1)*1.d10,v(1)
    call average_observables(step,tot_en)
    call evolve_classical(dtc)
    call hamiltonian(x,Hamil_diab,delH_dels)
    diff = Hamil_diab(2,2)-Hamil_diab(1,1)
    call compute_acceleration(state,delH_dels,acc)
    do iq =1,nqstep
      call rk4(ci,Hamil_diab,dtq)
      if (time >= 0.005d-12) then
        if(flag_hop ==0) then
          call compute_hop_prob( ci,Hamil_diab,state,dtq,hop_prob)
          call check_hop(hop_prob,state,state_new,flag_hop)
        endif
      endif
    enddo     
    if(flag_hop == 1) then
      if(state_new /= state) then
        call velocity_adjust(state,state_new,v,Hamil_diab,hop_allowed,delH_dels)
        if(hop_allowed == 1) then
          state = state_new
          !write(333,*)'after hop state=',state
          call compute_acceleration(state,delH_dels,acc)
          call compute_energy(state,v,Hamil_diab,pot_en,kin_en,tot_en)
        endif
      endif
    endif
    call apply_collapse(ci,state,dtc)
    !call compute_energy(state,v,Hamil_diab,pot_en,kin_en,tot_en)
    !call average_observables(step,tot_en)
    call write_output(step,nflag)
 enddo
  !close(777)
end subroutine run_trajectory

subroutine gaussian_random_number(rnd)
  !! generates gaussian distribution with center 0, sigma 1
  !! q0+sig*rnd gives center=q0, sigma=sig
  implicit none
  real*8,intent(out)::rnd
  real*8 rnd1,rnd2,pi

  pi=dacos(-1.d0)

  call random_number(rnd1)
  call random_number(rnd2)
  rnd = dsqrt(-2*log(rnd1))*dcos(2*pi*rnd2)

end subroutine gaussian_random_number

End Module fssh
