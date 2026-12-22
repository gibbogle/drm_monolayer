! Cancer cell state development

module cellstate
use global
!use chemokine
!use metabolism
use cycle_mod
implicit none

integer :: kcell_dividing = 0
logical :: first

contains

!-----------------------------------------------------------------------------------------
! Need to initialize site and cell concentrations when a cell divides and when there is
! cell death.
! dt seconds
! radiation dose has been separated out
!-----------------------------------------------------------------------------------------
subroutine GrowCells(dt,t_simulation,ok)
real(REAL_KIND) :: dt, t_simulation
logical :: ok
logical :: changed		! not used
integer :: kcell, idrug, ichemo
type(cell_type),pointer :: cp

!call logger('GrowCells: ')
tnow = t_simulation		! now = time at the start of the timestep
ok = .true.
call grower(dt,changed,ok)
!if (.not.ok) return
!call CellDeath(dt,ok)	! used only in metabolism model
!if (.not.ok) return
end subroutine

!-----------------------------------------------------------------------------------------
! The O2 concentration to use with cell kcell is either the intracellular concentration,
! or if use_extracellular_O2, the corresponding extracellular concentration
!-----------------------------------------------------------------------------------------
subroutine getO2conc(cp, C_O2)
type(cell_type), pointer :: cp
real(REAL_KIND) :: Cex, C_O2

!if (use_extracellular_O2 .and. istep > 1) then		! fix 30/04/2015
!    C_O2 = chemo(OXYGEN)%conc
!else
!    C_O2 = cp%Cin(OXYGEN)
!endif
end subroutine

!-----------------------------------------------------------------------------------------
! The glucose concentration to use with cell kcell is either the intracellular concentration,
! or if use_extracellular_O2 (!), the corresponding extracellular concentration
!-----------------------------------------------------------------------------------------
subroutine getGlucoseconc(cp, C_glucose)
type(cell_type), pointer :: cp
real(REAL_KIND) :: C_glucose

C_glucose = cp%Cin(GLUCOSE)
end subroutine

!-----------------------------------------------------------------------------------------
! Irradiate cells with dose (and duration tmin to be added)
!-----------------------------------------------------------------------------------------
subroutine Irradiation(dose,ok)
real(REAL_KIND) :: dose
logical :: ok
integer :: kcell, site(3), iv, ityp, n, kpar=0  !, idrug, im, ichemo
real(REAL_KIND) :: C_O2, SER, p_death, p_recovery, R, kill_prob, tmin, Cdrug, total
real(REAL_KIND) :: SER_OER(2)
integer :: phase_count(0:4)
real(REAL_KIND) :: ph_dist(0:4), totDSB(2)
integer :: iph, counts(4), jpp
type(cell_type), pointer :: cp
type(cycle_parameters_type), pointer :: ccp


!ityp = cp%celltype
ityp = 1
ccp => cc_parameters(ityp)
ok = .true.
Nirradiated = Ncells
t_irradiation = t_simulation
write(nflog,'(a,f8.3,i8,i4)') 'Irradiation: t, Nirradiated,istep: ',t_irradiation/3600,Nirradiated,istep
call get_phase_distribution(phase_count)
total = sum(phase_count)
ph_dist = 100*phase_count/total
write(nflog,'(a,5i6)') 'phase count: ',phase_count
write(nflog,'(a,5f8.2)') 'phase distribution: ',ph_dist
recorded_phase_dist(1,:) = ph_dist(:)
if (no_S_Iliakis) then
	write(*,*) '*** Iliakis is suppressed in S-phase ***'
	write(nflog,*) '*** Iliakis is suppressed in S-phase ***'
endif
write(nflog,*) 'dose_threshold: ',dose_threshold
!write(*,*) 'stopping ...'
!write(nflog,*) 'stopping ...'
!stop

nslow_sum = 0
pHR_sum = 0
pNHEJslow_sum = 0
fdecay_sum = 0

if (use_G1_CP_factor) then
    G1_CP_time = G1_CP_factor*dose*3600
endif
counts = 0
!call setupRadiation
!if (use_volume_method) then
!    do kcell = 1,nlist
!        if (colony_simulation) then
!            cp => ccell_list(kcell)
!        else
!            cp => cell_list(kcell)
!        endif
!	    if (cp%state == DEAD) cycle
!	    if (cp%radiation_tag) cycle	! we do not tag twice (yet)
!	    call getO2conc(cp,C_O2)
!	    ! Compute sensitisation SER
!	    if (Ndrugs_used > 0) then
!	        SER = getSER(cp,C_O2)
!	    else
!    	    SER = 1.0
!    	endif
!	    ityp = cp%celltype
!	    call get_kill_probs(ityp,dose,C_O2,SER,p_recovery,p_death)
!	    kill_prob = 1 - p_recovery
!	    R = par_uni(kpar)
!	    if (R < kill_prob) then
!		    cp%radiation_tag = .true.
!		    Nradiation_tag(ityp) = Nradiation_tag(ityp) + 1
!		    cp%p_rad_death = p_death
!		    if (LQ(ityp)%growth_delay_N > 0 .and. cp%Iphase) then
!			    cp%growth_delay = .true.
!			    cp%dt_delay = LQ(ityp)%growth_delay_factor*dose
!			    cp%N_delayed_cycles_left = LQ(ityp)%growth_delay_N
!		    else
!			    cp%growth_delay = .false.
!		    endif
!	    elseif (use_radiation_growth_delay_all .and. LQ(ityp)%growth_delay_N > 0) then
!		    cp%growth_delay = .true.
!		    cp%dt_delay = LQ(ityp)%growth_delay_factor*dose
!		    cp%N_delayed_cycles_left = LQ(ityp)%growth_delay_N
!	    else
!		    cp%growth_delay = .false.
!	    endif
!    enddo
!else
!    allocate(Psurvive(4*Ncells))
    NPsurvive = 0
    Napop = 0
    Nmitotic = 0
	Nsecond = 0
    tmin = 1.0      ! for now...
    n = 0
!	if (use_logistic) then
!		fDNAPK = logistic(C_SN39536)
!		write(nflog,'(a,2f8.3)') 'C_SN39536, fDNAPK: ',C_SN39536, fDNAPK
!	else
!		fDNAPK = exp(-0.693*C_SN39536/Chalf)
!	endif
    do kcell = 1,nlist
        kcell_now = kcell
        cp => cell_list(kcell)
        iph = min(cp%phase, M_phase)
        counts(iph) = counts(iph) + 1
!	    if (cp%state == DEAD .or. cp%state == DYING) cycle
!	    if (cp%phase <= G1_checkpoint) then
!	        cp%rad_state = 1
!	    elseif (cp%phase <= S_checkpoint) then
!	        cp%rad_state = 2
!	    else
!	        cp%rad_state = 3
!	    endif
		cp%rad_state = cp%phase		! cell phase at IR (dividing)
	    call getO2conc(cp,C_O2)
        ! Compute sensitisation SER
        if (Ndrugs_used > 0 .and. .not.use_inhibiter) then      ! Ask Bill - do we need SER??
!            SER = getSER(cp,C_O2)
        else
	        SER = 1.0
	    endif
!        SER_OER(1) = SER*(LQ(ityp)%OER_am*C_O2 + LQ(ityp)%K_ms)/(C_O2 + LQ(ityp)%K_ms)      ! OER_alpha NEEDS ATTENTION
!        SER_OER(2) = SER*(LQ(ityp)%OER_bm*C_O2 + LQ(ityp)%K_ms)/(C_O2 + LQ(ityp)%K_ms)      ! OER_beta
!        call radiation_damage(cp, ccp, dose, SER_OER(1), tmin)
        ! Not using LQ formalism
        SER = C_O2/(C_O2 + LQ(ityp)%K_ms)
		if (use_Iliakis) then
			if (cp%phase >= S_phase) then
				fsup = ksup**nIliakis/(ksup**nIliakis + (dose-dose_threshold)**nIliakis)
				if (use_ksupG2) then
					fsupG2 = ksupG2/(ksupG2 + dose)		! possibly should be a constant without dose dependence
				endif
			else
				fsup = 1
			endif
			if (cp%phase == S_phase .and. no_S_Iliakis) then 
                fsup = 1
            endif
		else
			fsup = 1.0
		endif
		if (kcell == 1) write(nflog,'(a,i4,4f8.3)') 'Irradiation: kcell,nIliakis,ksup,dose_threshold,fsup: ',kcell,nIliakis,ksup,dose_threshold,fsup
        SER = 1 ! turn off SER - Bill confirmed
        call cellIrradiation(cp,dose)
!        call radiation_damage(cp, ccp, dose, SER, tmin)
        ! Now check for possible death if the cell is in S-phase or M-phase
#if 0 
        dies = .false. 
        if (cp%phase == S_phase .and. (cp%N_PL > 0 .or. cp%N_IRL > 0)) then
            pchar = 'S'
            dies = mortality(cp,ccp,pchar)
        endif
        if (cp%phase == M_phase .and. (cp%N_PL > 0 .or. cp%N_IRL > 0 .or. cp%N_Ch1 > 0 .or. cp%N_Ch2 > 0)) then
            pchar = 'M'
            dies = mortality(cp,ccp,pchar)
        endif
        if (dies) then
			cp%radiation_tag = .true.	! tagged, but not DYING yet
		    Nradiation_tag(ityp) = Nradiation_tag(ityp) + 1
			call celldies(cp,.false.)
		endif
#endif
    enddo
    
if (check_G2_slow .and. nslow_sum > 0) then
    write(nflog,*)
    write(nflog,*) 'Prob of slow repair pathways in G2:'
    write(nflog,*) 'nslow_sum: ', nslow_sum
    write(nflog,*) 'pHR: ',pHR_sum/nslow_sum
    write(nflog,*) 'pNHEJslow: ',pNHEJslow_sum/nslow_sum
    write(nflog,*) 'fdecay: ',fdecay_sum/nslow_sum
    write(*,*) 'Prob of slow repair pathways in G2:'
    write(*,*) 'nslow_sum: ', nslow_sum
    write(*,*) 'pHR: ',pHR_sum/nslow_sum
    write(*,*) 'pNHEJslow: ',pNHEJslow_sum/nslow_sum
    write(*,*) 'fdecay: ',fdecay_sum/nslow_sum
endif

!endif
!call check_radiation
!write(logmsg,'(a,i6)') 'Did irradiation: # of IRL cells: ',n
!call logger(logmsg)
! For testing of inhibition, we need to fix the checkpoint delays (as a function of radiation dose.)
!if (use_fixed_CP) then
    G1_delay = 0    ! 3600*dose/6  ! was 0, try this
    S_delay = 3600*dose/6   ! 1h/6Gy
    G2_delay = 3600*dose    ! 1h/Gy
    write(*,'(a,3f8.0)') 'fixed CP delays (sec): ',G1_delay,S_delay,G2_delay
    if (.not.use_fixed_CP) write(*,'(a)') '(Not using fixed delays)'
!endif
total = 0
do kcell = 1,nlist
    cp => cell_list(kcell)
    total = total + cp%totDSB0
!    if (kcell <= 10) write(nflog,'(a,i6,f9.1)') 'totDSB0: ',kcell,cp%totDSB0
enddo
if (single_cell) then
	do jpp = 1,2
		totDSB(jpp) = sum(cp%DSB(:,jpp))
    enddo
    write(nflog,'(a,3f8.1)') 'At IR: DSB: ',totDSB,sum(totDSB)
endif

repratefactor(1:2) = fDNAPK
repratefactor(3) = 1

write(*,*) 'Irradiation: phase counts: ',counts
write(nflog,*) 'At irradiation, istep, total DSB: ',istep, total
end subroutine

#if 0
!-----------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------
subroutine check_radiation
type(cell_type), pointer :: cp
type(cycle_parameters_type), pointer :: ccp
integer :: kcell, n
real(REAL_KIND) :: aveCh1, aveCh2, aveIRL, avePL

n = 0
aveCh1 = 0 
aveCh2 = 0 
aveIRL = 0 
avePL = 0
do kcell = 1,nlist
    cp => cell_list(kcell)
    if (cp%state == DEAD .or. cp%state == DYING) cycle
	n = n+1
	aveCh1 = aveCh1 + cp%N_Ch1
	aveCh2 = aveCh2 + cp%N_Ch2
	aveIRL = aveIRL + cp%N_IRL
	avePL = avePL + cp%N_PL
!	write(nflog,*) 'kcell, N_PL: ',kcell,cp%N_PL
enddo
write(nflog,*) 'check_radiation: n,ndying: ',n,nlist-n
write(nflog,'(a,f9.3)') 'aveCh1: ',aveCh1/n
write(nflog,'(a,f9.3)') 'aveCh2: ',aveCh2/n
write(nflog,'(a,f9.3)') 'aveIRL: ',aveIRL/n
write(nflog,'(a,f9.3)') 'avePL: ',avePL/n

end subroutine

!-----------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------
function getSER(cp,C_O2) result(SER)
type(cell_type), pointer :: cp
real(REAL_KIND) ::C_O2, SER
real(REAL_KIND) :: Cs							! concentration of radiosensitising drug
real(REAL_KIND) :: SER_max0, SER_Km, SER_KO2	! SER parameters of the drug
real(REAL_KIND) :: SERmax						! max sensitisation at the drug concentration
integer :: ityp, idrug, iparent, ichemo, im

ityp = cp%celltype
SER = 1.0
do idrug = 1,Ndrugs_used
!    ichemo = 4 + 3*(idrug-1)
    iparent = DRUG_A + 2*(idrug-1)
    if (.not.chemo(ichemo)%present) cycle
    do im = 0,1
!	    ichemo = 4 + 3*(idrug-1) + im
	    ichemo = iparent + im
	    if (drug(idrug)%sensitises(ityp,im)) then
		    Cs = cp%Cin(ichemo)	! concentration of drug/metabolite in the cell
		    SER_max0 = drug(idrug)%SER_max(ityp,im)
		    SER_Km = drug(idrug)%SER_Km(ityp,im)
		    SER_KO2 = drug(idrug)%SER_KO2(ityp,im)
		    SERmax = (Cs*SER_max0 + SER_Km)/(Cs + SER_Km)
		    SER = SER*(C_O2 + SER_KO2*SERmax)/(C_O2 + SER_KO2)
	    endif
    enddo
enddo
end function
#endif

!-----------------------------------------------------------------------------------------
! A cell that receives a dose of radiation either recovers completely before reaching 
! mitosis or retains damage that has a probability of causing cell death during mitosis.
! A damaged cell that does not die at this point passes the damage on to the progeny cells.
! The probability of complete recovery = p_recovery = p_r
! The probability of death for a damaged cell at mitosis = p_death = p_d
! To ensure that the short-term death probability is consistent with the previous
! LQ formulation, we require p_d(1-p_r) = kill_prob as previously calculated.
! If p_d is determined (currently it is fixed), then 1-p_r = kill_prob/p_d,
! therefore p_r = 1 - kill_prob/p_d
! NOT USED
!-----------------------------------------------------------------------------------------
!subroutine get_kill_probs(ityp,dose,C_O2,SER,p_recovery,p_death)
!integer :: ityp
!real(REAL_KIND) :: dose, C_O2, SER, p_recovery, p_death
!real(REAL_KIND) :: OER_alpha_d, OER_beta_d, expon, kill_prob_orig
!
!OER_alpha_d = dose*(LQ(ityp)%OER_am*C_O2 + LQ(ityp)%K_ms)/(C_O2 + LQ(ityp)%K_ms)
!OER_beta_d = dose*(LQ(ityp)%OER_bm*C_O2 + LQ(ityp)%K_ms)/(C_O2 + LQ(ityp)%K_ms)
!
!OER_alpha_d = OER_alpha_d*SER
!OER_beta_d = OER_beta_d*SER
!
!expon = LQ(ityp)%alpha_H*OER_alpha_d + LQ(ityp)%beta_H*OER_beta_d**2
!p_recovery = exp(-expon)	! = SF
!p_death = LQ(ityp)%death_prob
!end subroutine

!-----------------------------------------------------------------------------------------
! Cells can be tagged to die, or finally die of anoxia or aglucosia, or they can be tagged 
! for death at division time if the drug is effective.
! Note: if simulating colony, no tagging, no death from anoxia, aglucosia
!-----------------------------------------------------------------------------------------
subroutine CellDeath(dt,ok)
real(REAL_KIND) :: dt
logical :: ok
integer :: kcell, nlist0, site(3), i, ichemo, idrug, im, ityp, killmodel, kpar=0 
real(REAL_KIND) :: C_O2, C_glucose, Cdrug, n_O2, kmet, Kd, dMdt, kill_prob, dkill_prob, death_prob,survival_prob
real(REAL_KIND) :: t_dying
logical :: anoxia_death, aglucosia_death
real(REAL_KIND) :: R, delayed_death_prob, factor
type(drug_type), pointer :: dp
type(cell_type), pointer :: cp
type(cycle_parameters_type), pointer :: ccp

!call logger('CellDeath')
ok = .true.
!if (colony_simulation) then
!    return
!endif

!tnow = istep*DELTA_T	! seconds
nlist0 = nlist
first = .true.
do kcell = 1,nlist
    if (colony_simulation) then
        cp => ccell_list(kcell)
!        write(*,*) 'colony: in CellDeath: kcell, state: ',kcell,cp%state
    else
        cp => cell_list(kcell)
    endif
	ityp = cp%celltype
	ccp => cc_parameters(ityp)
	if (cp%state == DEAD) cycle
	if (cp%state == DYING) then
	    t_dying = tnow - cp%tag_time
!	    if (t_dying < ccp%t_apoptosis_hi) then
!	        factor = 1
!		else
!		    factor = ccp%f_apoptosis_rate_lo
!		endif
!		delayed_death_prob = factor*ccp%apoptosis_rate*dt/3600
!		R = par_uni(kpar)
!	    if (R < delayed_death_prob) then
        if (t_dying >= cp%apoptosis_delay) then
!		if (colony_simulation) &
!		    write(*,'(a,i8,4f8.2)') 'kcell,tnow, t_dying, delay: ',kcell,tnow/3600,t_dying/3600,cp%apoptosis_delay/3600 
!		    write(nflog,'(a,i8,4f8.2)') 'kcell,tnow, t_dying, delay: ',kcell,tnow/3600,t_dying/3600,cp%apoptosis_delay/3600
	        kcell_now = kcell	! just for gaplist
			call CellDies(cp,.true.)
		endif
		cycle
	endif	
	call getO2conc(cp,C_O2)
!	if (cp%ATP_tag) then
!		NATP_tag(ityp) = NATP_tag(ityp) + 1
!		cp%dVdt = 0
!		call celldies(cp,.false.)
!		cycle
!	endif
!	if (cp%GLN_tag) then
!		NGLN_tag(ityp) = NGLN_tag(ityp) + 1
!		cp%dVdt = 0
!		call celldies(cp,.false.)
!		cycle
!	endif
	
#if 0			
	else
		anoxia_death = chemo(OXYGEN)%controls_death
		aglucosia_death = chemo(GLUCOSE)%controls_death
		if (cp%anoxia_tag) then
			if (tnow >= cp%t_anoxia_die) then
				call celldies(cp,.false.)
!				Nanoxia_dead(ityp) = Nanoxia_dead(ityp) + 1
				cycle
			endif
		else
			if (anoxia_death .and. C_O2 < anoxia_threshold) then
				cp%t_anoxia = cp%t_anoxia + dt
				if (cp%t_anoxia > t_anoxia_limit) then
					cp%t_anoxia_die = tnow + anoxia_death_delay	! time that the cell will die
					if (.not.cp%anoxia_tag) then	! don't retag
						Nanoxia_tag(ityp) = Nanoxia_tag(ityp) + 1
					endif
					cp%anoxia_tag = .true.						! tagged to die later
				endif
			else
				cp%t_anoxia = 0
			endif
		endif
		
		call getGlucoseconc(cp,C_glucose)
		if (cp%aglucosia_tag) then
			if (tnow >= cp%t_aglucosia_die) then
				call celldies(cp,.false.)
!				Naglucosia_dead(ityp) = Naglucosia_dead(ityp) + 1
				cycle
			endif
		else
			if (aglucosia_death .and. C_glucose < aglucosia_threshold) then
				cp%t_aglucosia = cp%t_aglucosia + dt
				if (cp%t_aglucosia > t_aglucosia_limit) then
					cp%t_aglucosia_die = tnow + aglucosia_death_delay	! time that the cell will die
					if (.not.cp%aglucosia_tag) then	! don't retag
						Naglucosia_tag(ityp) = Naglucosia_tag(ityp) + 1
					endif
					cp%aglucosia_tag = .true.						! tagged to die later
				endif
			else
				cp%t_aglucosia = 0
			endif
		endif
!	endif
	
	do idrug = 1,ndrugs_used	
		ichemo = DRUG_A + 2*(idrug-1)
		if (.not.chemo(ichemo)%present) cycle
		if (cp%drug_tag(idrug)) cycle	! don't tag more than once
		dp => drug(idrug)
		kill_prob = 0
		death_prob = 0
		survival_prob = 1
		do im = 0,1
			if (.not.dp%kills(ityp,im)) cycle
			killmodel = dp%kill_model(ityp,im)		! could use %drugclass to separate kill modes
			Cdrug = cp%Cin(ichemo + im)
			Kd = dp%Kd(ityp,im)
			n_O2 = dp%n_O2(ityp,im)
			kmet = (1 - dp%C2(ityp,im) + dp%C2(ityp,im)*dp%KO2(ityp,im)**n_O2/(dp%KO2(ityp,im)**n_O2 + C_O2**n_O2))*dp%Kmet0(ityp,im)
			dMdt = kmet*Cdrug
			if (first) write(nflog,'(a,4e12.3)') 'Kmet0,C_O2,kmet,Cdrug: ',dp%Kmet0(ityp,im),C_O2,kmet,Cdrug
			call getDrugKillProb(killmodel,Kd,dMdt,Cdrug,dt,dkill_prob)
!			kill_prob = kill_prob + dkill_prob
			survival_prob = survival_prob*(1 - dkill_prob)
			death_prob = max(death_prob,dp%death_prob(ityp,im))
			first = .false.
		enddo
		kill_prob = 1 - survival_prob
	    if (par_uni(kpar) < kill_prob) then	
			cp%p_drug_death(idrug) = death_prob
			cp%drug_tag(idrug) = .true.
            Ndrug_tag(idrug,ityp) = Ndrug_tag(idrug,ityp) + 1
		endif
	enddo
#endif
enddo
end subroutine

!-----------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------
subroutine getDrugKillProb(kill_model,Kd,dMdt,Cdrug,dt,dkill_prob)
integer :: kill_model
real(REAL_KIND) :: Kd, dMdt, Cdrug, dt, dkill_prob
real(REAL_KIND) :: SF, dtstep, kill_prob, c
integer :: Nsteps, istep

write(*,*) 'getDrugKillProb: should not get here'
stop
if (kill_model == 1) then
	c = Kd*dMdt
elseif (kill_model == 2) then
	c = Kd*dMdt*Cdrug
elseif (kill_model == 3) then
	c = Kd*dMdt**2
elseif (kill_model == 4) then
	c = Kd*Cdrug
elseif (kill_model == 5) then
	c = Kd*Cdrug**2
endif
SF = exp(-c*dt)
if (first) write(nflog,'(a,5e12.3)') 'Cdrug,dMdt,c,dt,SF: ',Cdrug,dMdt,c,dt,SF
dkill_prob = 1 - SF
end subroutine

!-----------------------------------------------------------------------------------------
! A cell that dies must be subtracted from any counts it is on.
! Now the delay between tagging and death is generated as a r.v.
!-----------------------------------------------------------------------------------------
subroutine CellDies(cp,now)
type(cell_type), pointer :: cp
!subroutine CellDies(kcell,now)
!integer :: kcell
logical :: now
integer :: site(3), ityp, idrug

!if (colony_simulation) then
!    cp => ccell_list(kcell)
!else
!    cp => cell_list(kcell)
!endif
ityp = cp%celltype
if (.not.now) then
    if (cp%state == DYING) then
        ! cell was already tagged to die
    else
    	cp%state = DYING
write(*,*) 'cp%state = DYING in CellDies'
stop
    	cp%tag_time = tnow;
    	cp%apoptosis_delay = ApoptosisDelay(ityp)
	    Ndying(ityp) = Ndying(ityp) + 1
	    if (cp%rad_state > 0) then
            rad_count(4) = rad_count(4) + 1
        endif
	endif
	return
endif
! The cell dies now
if (cp%rad_state > 0) then
    rad_count(5) = rad_count(5) + 1
endif
if (cp%state == DYING) then
	Ndying(ityp) = Ndying(ityp) - 1
endif
Ncells = Ncells - 1
Ncells_type(ityp) = Ncells_type(ityp) - 1
Ndead(ityp) = Ndead(ityp) + 1
#if 0
if (cp%ATP_tag) then
	NATP_tag(ityp) = NATP_tag(ityp) - 1
	NATP_dead(ityp) = NATP_dead(ityp) + 1
endif
if (cp%GLN_tag) then
	NGLN_tag(ityp) = NGLN_tag(ityp) - 1
	NGLN_dead(ityp) = NGLN_dead(ityp) + 1
endif
#endif
do idrug = 1,ndrugs_used
	if (cp%drug_tag(idrug)) then
		Ndrug_tag(idrug,ityp) = Ndrug_tag(idrug,ityp) - 1
		Ndrug_dead(idrug,ityp) = Ndrug_dead(idrug,ityp) + 1
	endif
enddo
if (cp%radiation_tag) then
	Nradiation_tag(ityp) = Nradiation_tag(ityp) - 1
	Nradiation_dead(ityp) = Nradiation_dead(ityp) + 1
!	if (colony_simulation) then
!	    write(*,'(a,i8,i3,2f8.2)') 'Death: ',kcell_now,cp%generation,tnow/3600,(tnow - cp%tag_time)/3600
!	endif
endif
cp%state = DEAD
!if (colony_simulation) write(*,*) 'colony: dead: ',kcell 

ngaps = ngaps + 1
if (ngaps > max_ngaps) then
    write(logmsg,'(a,i6,i6)') 'CellDies: ngaps > max_ngaps: ',ngaps,max_ngaps
    call logger(logmsg)
    stop
endif
gaplist(ngaps) = kcell_now
end subroutine

!-----------------------------------------------------------------------------------------
! When Y is normal N(p1,p2) then X = exp(Y) is lognormal with
!   median = m = exp(p1)
!   shape  = s = exp(p2)
! Also median = m = mean/(s^2/2)
!-----------------------------------------------------------------------------------------
function ApoptosisDelay(ityp) result(delay)
integer :: ityp
real(REAL_KIND) :: delay
integer :: kpar = 0
real(REAL_KIND) :: shape, median, p1, p2, R
real(REAL_KIND) :: min_delay = 12
type(cycle_parameters_type), pointer :: ccp

ccp => cc_parameters(ityp)
median = ccp%apoptosis_median
shape = ccp%apoptosis_shape
p1 = log(median)
p2 = log(shape)
R = rv_lognormal(p1,p2,kpar)
delay = (min_delay + R)*3600   ! convert h -> s
!write(*,'(a,4f8.3)') 'delay: ',median,shape,R,delay/3600
end function

#if 0
!-----------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------
subroutine AddToMedium(cp,site)
integer :: kcell, site(3)
integer :: ichemo
real(REAL_KIND) :: V, Cex(MAX_CHEMO), Cin(MAX_CHEMO)
type(cell_type),pointer :: cp
return

!Cex = occupancy(site(1),site(2),site(3))%C
Cin = cp%Cin
V = cp%V
do ichemo = 1,MAX_CHEMO
	if (.not.chemo(ichemo)%used) cycle
	chemo(ichemo)%medium_M = chemo(ichemo)%medium_M + V*Cin(ichemo) + (Vsite_cm3 - V)*Cex(ichemo)
enddo
end subroutine

!-----------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------
subroutine RemoveFromMedium
integer :: ichemo

do ichemo = 1,MAX_CHEMO
	if (.not.chemo(ichemo)%used) cycle
	if (chemo(ichemo)%constant) cycle
	chemo(ichemo)%medium_M = chemo(ichemo)%medium_M - Vsite_cm3*chemo(ichemo)%medium_Cbnd
enddo
end subroutine
#endif

!-----------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------
subroutine test_CellDivision(ok)
logical :: ok
integer :: kcell, kpar=0

kcell = random_int(1,nlist,kpar)
call divider(kcell,1,ALIVE,ok)
end subroutine

!------------------------------------------------------------------------
!------------------------------------------------------------------------
function CA_Psurvive(cp) result(P)
type(cell_type), pointer :: cp
real(8) :: DSB(NP,2), totDSB(2), Nmis(2), Paber(2), Pmit(2), P
real(8) :: CPdelay, fCPdelay
integer :: k, jpp

DSB = cp%DSB
do jpp = 1,2
    totDSB(jpp) = sum(DSB(:,jpp))
enddo
Nmis = cp%Nmis

do k = 1,2
    Pmit(k) = exp(-mitRate(k)*totDSB(k))
enddo
if (cp%phase0 < M_phase) then   ! G1, S, G2
    CPdelay = get_CPdelay(cp)
    if (CPdelay < CPdelay0) then
        fCPdelay = 1
    else
        fCPdelay = exp(-kCPdelay*(CPdelay - CPdelay0))
    endif
    Paber(1) = exp(-2*Klethal(1)*Nmis(1))
    Paber(2) = exp(-Klethal(2)*Nmis(2))
    P = Pmit(1)*Pmit(2)*Paber(1)*Paber(2)*fCPdelay 
else
	P = -1	! this is M-phase
endif
end function

!-----------------------------------------------------------------------------------------
! Cell growth, death and division are handled here.  Division occurs when cell volume 
! exceeds the divide volume. 
! As the cell grows we need to adjust both Cin and Cex to maintain mass conservation.
! GROWTH DELAY
! When a cell has received a dose of radiation (or possibly drug - not yet considered)
! the cycle time is increased by an amount that depends on the dose.  The delay may be
! transmitted to progeny cells.
! 
! NOTE: now the medium concentrations are not affected by cell growth
!-----------------------------------------------------------------------------------------
subroutine grower(dt, changed, ok)
real(REAL_KIND) :: dt
logical :: changed, ok
integer :: k, kcell, nlist0, ityp, idrug, prev_phase, kpar=0
type(cell_type), pointer :: cp
type(cycle_parameters_type), pointer :: ccp
real(REAL_KIND) :: rr(3), c(3), rad, d_desired, R, rrsum, pdeath, mitosis_duration, f_CP
real(REAL_KIND) :: PS, Ntot, tIR, tnow_h, Psurv
integer :: ndone, cnt
logical :: stuck
real(REAL_KIND) :: fslow(3), Cdrug
integer :: nslow(3)
integer, parameter :: MAX_DIVIDE_LIST = 100000
integer :: ndivide, divide_list(MAX_DIVIDE_LIST)
logical :: drugkilled, radkilled
logical :: divide, tagged
real(REAL_KIND) :: maxlife_hours = 4*24	! X = 4

ok = .true.
changed = .false.
nlist0 = nlist
ndivide = 0

ndone = 0
SFdone = .false.
! Note that Caverage is used, although it should be used when the drug conc is constant
! This is because drug halflife is being shoe-horned into the model quickly
if (use_drug_halflife) then
!    Cdrug = Caverage(MAX_CHEMO + DRUG_A)
!    Cdrug = Cdrug*exp(-Khalflife*dt/3600)
! Try this !!!!
    Cdrug = drug_conc0*exp(-Khalflife*(t_simulation - drug_time)/3600)
!	write(*,'(a,3e12.3)') 'grower: ',drug_time/3600, t_simulation/3600,Cdrug
!    Caverage(MAX_CHEMO + DRUG_A) = Cdrug
endif

tIR = (tnow - t_irradiation)/3600
tnow_h = tnow/3600
fslow = 0
nslow = 0
call output_DSBs(tIR)
do kcell = 1,nlist0
	kcell_now = kcell
	if (colony_simulation) then
	    cp => ccell_list(kcell)
!	    write(*,*) 'colony: grower: state,phase: ',cp%state,cp%phase
	else
    	cp => cell_list(kcell)
    endif
!	if (kcell == 5 .and. cp%psurvive > 0) write(*,'(a,3i6)') 'grower: kcell, phase, state: ',kcell,cp%phase,cp%state
!   if (cp%state == DIVIDED) cycle
!	if (cp%state == DEAD) cycle
!	if (cp%state == DYING) cycle
!	if (kcell == 11) write(*,'(a,2i3,f6.3)') 'grower: kcell,phase,progress: ',kcell,cp%phase,cp%progress
    if (use_SF .and. cp%state == EVALUATED) cycle

!	if (tIR > maxlife_hours) then
!		cp%Psurvive = 0
!		cp%state = EVALUATED
!!		if (kcell <= 100) write(nflog,'(a,2i4,f8.3)') 'Psurvive = 0: kcell, phase, CC_act: ',kcell,cp%phase,cp%CC_act
!		cycle
!	endif	
	ndone = ndone + 1
    ! start cell simulation----------------------------------------------------------
	ityp = cp%celltype
	ccp => cc_parameters(ityp)
	divide = .false.
!	mitosis_duration = ccp%T_M
    mitosis_duration = cp%mitosis_duration
    prev_phase = cp%phase
	if (cp%phase < M_phase) then
	    call growcell(cp,dt,f_CP)
		if (kcell == 1) then
	        nslow(cp%phase) = nslow(cp%phase) + 1
	        fslow(cp%phase) = fslow(cp%phase) + f_CP
	    endif
	endif

! This might not be correct, Bill to decide if SF is to be computed at CA
!	if (tnow_h > CA_time_h .and. cp%state /= EVALUATED) then
!		Psurv = CA_Psurvive(cp)
!!		cp%Psurvive = Psurv
!!		cp%state = EVALUATED
!		if (kcell_now <= 10) then
!			cp%state = EVALUATED
!			write(*,'(a,i4,2f8.2,e12.3)') 'kcell, tnow, CA_time_h, Psurv: ',kcell_now, tnow/3600, CA_time_h,Psurv
!		endif
!	endif

	if (kcell == -1) write(nflog,'(a,2i4,6f6.1)') 'pre-log_timestep: istep, phase, DSB: ',istep, cp%phase, cp%DSB(1:3,1:2)
    call log_timestep(cp, ccp, dt)
	if (kcell == -1) write(nflog,'(a,2i4,6f6.1)') 'post-log_timestep: istep, phase, DSB: ',istep, cp%phase, cp%DSB(1:3,1:2)
    if (cp%phase == M_phase) then
!        if (istep == 0) write(nflog,'(a,i6,f6.3)') 'Enter M_phase: kcell, time: ',kcell_now,t_simulation/3600
!        write(nflog,*)
		cp%mitosis = 0
		cp%t_start_mitosis = tnow
		ncells_mphase = ncells_mphase + 1
		! Need to record clonogenic SP at first mitosis
        cp%phase = dividing
!        if (kcell_now <= 10) write(nflog,'(a,i6,3f8.2)') 'grower: start mitosis counter',kcell_now, tnow/3600, istep*DELTA_T/3600, t_simulation/3600
    endif
!if (istep > 230) write(*,'(a,4i6,f8.3)') 'left kcell, phase0, phase, state, CC_act: ',kcell,cp%phase0,cp%phase,cp%state,cp%CC_act
	if (kcell == -1) write(nflog,'(a,2i4,6f6.1)') 'istep, phase, DSB: ',istep, cp%phase, cp%DSB(1:3,1:2)
    if (cp%phase == dividing) then
		drugkilled = .false.
		do idrug = 1,ndrugs_used
			if (cp%drug_tag(idrug)) then
				call celldies(cp,.false.)
				drugkilled = .true.
				exit
			endif
		enddo
		if (drugkilled) cycle
		cp%mitosis = (tnow - cp%t_start_mitosis)/mitosis_duration
!        if (kcell <= 10) write(nflog,'(a,i6,2f10.1,2f8.3)') 'grower: kcell, mitosis: ',kcell, tnow, cp%t_start_mitosis,mitosis_duration/3600,cp%mitosis
		
        if (cp%mitosis >= 1) then
			cp%G2_time = tnow - cp%t_start_G2
! if use_SF (i.e. we are computing SF_ave) then only cells not satisfying (is_radiation .and. cp%Psurvive < 0) need to divide
! if allow_second_mitosis = true, need to account for cells with phase0 = M_phase.
!			write(*,'(a,2L4,f8.3)') 'use_SF, is_radiation, cp%Psurvive: ',use_SF, is_radiation, cp%Psurvive
!			if (cp%phase0 == M_phase) write(nflog,*) 'Cell with IR in M: ',kcell
! New method (14/02/25)
			if (allow_second_mitosis .and. (cp%phase0 == M_phase)) then		! mitotic cell
				if (cp%t_divide_last < 0) then
                    Ntot = sum(cp%DSB)
					PS = exp(-kmit*Ntot)
					R = par_uni(kpar)
					if (R > PS) then	! the cell is fated to die
!						cp%state = DYING
!						cp%Psurvive = 0
!						divide (1 new cell) and set state = DYING for both daughters
!						write(nflog,*) 'cell with IR at M has dying daughters: ',kcell, cp%phase0, cp%rad_state
						call divider(kcell, 1, DYING, ok)
!						write(nflog,*) 'M-cell divides, dies: ',kcell
					else
!						divide (1 new cell) and set state = ALIVE for both daughters
!						write(nflog,*) 'divide cell with IR at M: ',kcell, cp%phase0, cp%rad_state
						call divider(kcell, 1, ALIVE, ok)
!						write(nflog,*) 'M-cell divides, survives: ',kcell
					endif
				else	! cells at M2
					if (use_SF) then	! evaluate Psurvive
						if (cp%state == DYING) then		 
							cp%Psurvive = 0
							cp%state = EVALUATED
!							write(nflog,'(a,2i6,f8.3)') 'was DYING cell: kcell,state,Psurvive: ',kcell,cp%state,cp%Psurvive
						else	
!							evaluate Psurvive, set state = EVALUATED
							call survivalProbability(cp)				
							cp%state = EVALUATED
						endif
					else
!						divide (1 new cell) and set state = ALIVE for both daughters
						call divider(kcell, 1, ALIVE, ok)
					endif
				endif
			else		! non-mitotic cell
				if (use_SF) then
!					evaluate Psurvive and set state = EVALUATED
					call survivalProbability(cp)
					cp%state = EVALUATED
				else
!					divide (1 new cell) and set state = ALIVE for both daughters
!					write(nflog,*) 'Non-mitotic cell divides: ',kcell
					call divider(kcell, 1, ALIVE, ok)
                endif
			endif
		endif
	endif
enddo
!write(*,*) 'ndone = ',ndone
SFdone = (ndone == 0)

#if 0
			if (allow_second_mitosis .and. (cp%phase0 == M_phase)) then
				write(nflog,*) 'end of mitosis, kcell,t_divide_last: ',kcell,cp%t_divide_last
				if (use_SF) then
					if (is_radiation .and. cp%t_divide_last > 0) then
						call survivalProbability(cp)
					else
						divide = .true.
					endif
				else
					divide = .true.
				endif
			else
				if (use_SF) then
					if (is_radiation .and. cp%Psurvive < 0) then
						if (test_run) write(nflog,'(a,i6,f6.3)') 'Exit M_phase, get P_survive: kcell, time: ',kcell,t_simulation/3600
						call survivalProbability(cp)
					else
						divide = .true.
					endif
				else
					divide = .true.
				endif
			endif
		endif
    endif
	if (divide) then
		cp%phase = G1_phase
!        if (expt_ID == 1) cycle		! we do simulate cell division for PDJ, not for SFALL
		ndivide = ndivide + 1
		if (ndivide > MAX_DIVIDE_LIST) then
		    write(logmsg,*) 'Error: growcells: MAX_DIVIDE_LIST exceeded: ',MAX_DIVIDE_LIST
		    call logger(logmsg)
		    ok = .false.
		    return
		endif
		divide_list(ndivide) = kcell
	endif
enddo
do k = 1,3
    if (nslow(k) > 0) then
        fslow(k) = fslow(k)/nslow(k)
    endif
enddo
!if (mod(istep,1) == 0) write(nflog,'(a,2i6,4x,2f8.3)') 'nslow, fslow: ',nslow(1:2),fslow(1:2)
do k = 1,ndivide
	changed = .true.
	kcell = divide_list(k)
	if (colony_simulation) then
	    cp => ccell_list(kcell)
	else
    	cp => cell_list(kcell)
    endif
	call divider(kcell, ok)
	if (.not.ok) return
enddo
#endif    
end subroutine


!-----------------------------------------------------------------------------------------
! Need to check phase-dependence of growth
! colony_simulation not fixed
!-----------------------------------------------------------------------------------------
subroutine growcell(cp, dt, f_CP)
type(cell_type), pointer :: cp
real(REAL_KIND) :: dt, f_CP
real(REAL_KIND) :: Cin_0(NCONST), Cex_0(NCONST)		! at some point NCONST -> MAX_CHEMO
real(REAL_KIND) :: dVdt,  Vin_0, dV,  metab_O2, metab_glucose, metab, Cdrug(2)
integer :: ityp, iph
logical :: oxygen_growth, glucose_growth, tagged

if (cp%phase >= M_phase) then
!   Note: no growth in checkpoints
!	write(nflog,*) 'no growth - kcell,phase: ',kcell_now,cp%phase
    cp%dVdt = 0
	return
endif
metab = 1
ityp = cp%celltype

#if 0
!if (use_metabolism .and. cp%metab%A_rate < r_Ag) then
!	cp%dVdt = 0
!!	if (kcell_now == 1) write(nflog,'(a,i8,2e12.3)') 'A_rate < ATPg: ', kcell_now, cp%metab%A_rate, r_Ag
!	return
!endif
if (colony_simulation) then
	if (use_metabolism) then
!		cp%metab%Itotal = cp%metab%Itotal + dt*cp%metab%I_rate
!		dVdt = max_growthrate(ityp)*cp%metab%I_rate/cp%metab%I_rate_max	! ***** Convert %I_rate to %dVdt *****
!		dVdt = cp%growth_rate_factor*dVdt
!		metab = cp%metab%I_rate/cp%metab%I_rate_max
        metab = 1
		dVdt = get_dVdt(cp,metab)
	else
		metab = 1
		dVdt = get_dVdt(cp,metab)
	endif
else
	if (use_metabolism) then
!		cp%metab%Itotal = cp%metab%Itotal + dt*cp%metab%I_rate
		! need to set cp%dVdt from cp%metab%I_rate
!		dVdt = max_growthrate(ityp)*cp%metab%I_rate/cp%metab%I_rate_max	! ***** Convert %I_rate to %dVdt *****
!		dVdt = cp%growth_rate_factor*cp%dVdt
!		metab = cp%metab%I_rate/cp%metab%I_rate_max
!		metab = cp%metab%I_rate/r_Iu	
!		dVdt = get_dVdt(cp,metab)
	elseif (use_constant_growthrate) then   !to enable metabolism short-cicuit
        dVdt = max_growthrate(ityp)
    else
		oxygen_growth = chemo(OXYGEN)%controls_growth
		glucose_growth = chemo(GLUCOSE)%controls_growth
		Cin_0 = cp%Cin
		metab_O2 = O2_metab(Cin_0(OXYGEN))	! Note that currently growth depends only on O2
		metab_glucose = glucose_metab(Cin_0(GLUCOSE))   
		if (oxygen_growth .and. glucose_growth) then
			metab = metab_O2*metab_glucose
		elseif (oxygen_growth) then
			metab = metab_O2
		elseif (glucose_growth) then
			metab = metab_glucose
		endif
!		dVdt = get_dVdt(cp,metab)
!		if (suppress_growth) then	! for checking solvers
!			dVdt = 0
!		endif
	endif
endif
#endif

! Here compute the progress factor %fp, used in cycle.f90
! This is definitive
iph = cp%phase

if (use_CPs) then
	f_CP = slowdown(cp)
else
	f_CP = 1
endif

if (.not.is_radiation .and. f_CP < 1.0) then
    write(*,*) 'growcell: f_CP < 1'
    stop
endif
cp%fp = metab*f_CP/cp%fg(cp%phase)
!if (single_cell) write(nflog,'(a,3e13.4)') 'growcell: f_CP,fg,fp',f_CP,cp%fg(cp%phase),cp%fp
cp%dVdt = cp%fp*max_growthrate(ityp)
Cdrug(:) = cp%Cin(DRUG_A:DRUG_A+1)
Vin_0 = cp%V
cp%V = Vin_0 + dt*cp%dVdt
cp%Cin(DRUG_A:DRUG_A+1) = Cdrug(:)*Vin_0/cp%V
if (isnan(cp%dVdt)) then
    write(*,*) 'growcell: dVdt is NaN: ',kcell_now,cp%phase
    write(*,'(a,4e12.3)') 'fg, metab, f_CP, fp: ',cp%fg(cp%phase), metab, f_CP, cp%fp
    stop
endif
!write(*,'(a,5e12.3)') 'growcell: f_CP,metab,fg,fp,pATM: ', f_CP,metab,cp%fg(cp%phase),cp%fp,cp%pATM

end subroutine

#if 0
!-----------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------
subroutine SetInitialGrowthRate
integer :: kcell, ityp
real(REAL_KIND) :: C_O2, C_glucose, metab, metab_O2, metab_glucose, dVdt
logical :: oxygen_growth, glucose_growth
type(cell_type), pointer :: cp

oxygen_growth = chemo(OXYGEN)%controls_growth
glucose_growth = chemo(GLUCOSE)%controls_growth
do kcell = 1,nlist
    if (colony_simulation) then
        cp => ccell_list(kcell)
    else
        cp => cell_list(kcell)
    endif
	if (cp%state == DEAD) cycle
	ityp = cp%celltype
	if (use_metabolism) then
	    metab = 1
	    dVdt = get_dVdt(cp,metab)
	else
	    dVdt = max_growthrate(ityp)
	endif
	if (suppress_growth) then	! for checking solvers
		dVdt = 0
	endif
	cp%dVdt = dVdt
enddo
end subroutine
#endif

!-----------------------------------------------------------------------------------------
! Need to account for time spent in mitosis.  Because there is no growth during mitosis,
! the effective divide_time must be reduced by mitosis_duration.
! Note that TERMINAL_MITOSIS is the only option.
!-----------------------------------------------------------------------------------------
function get_dVdt(cp, metab) result(dVdt)
type(cell_type), pointer :: cp
real(REAL_KIND) :: metab, dVdt
integer :: ityp
real(REAL_KIND) :: r_mean, c_rate, mitosis_duration
type(cycle_parameters_type), pointer :: ccp

!if (cp%state == DYING) then
!    dVdt = 0
!    return
!endif
ityp = cp%celltype
ccp => cc_parameters(ityp)
!mitosis_duration = ccp%T_M
mitosis_duration = cp%mitosis_duration
if (use_cell_cycle) then
    if (use_constant_growthrate) then
        dVdt = max_growthrate(ityp)
    else
        dVdt = metab*max_growthrate(ityp)
    endif
else
    if (use_V_dependence) then
	    if (use_constant_divide_volume) then
		    dVdt = metab*log(2.0)*cp%V/(cp%divide_time - mitosis_duration)
	    else
		    c_rate = log(2.0)/(divide_time_mean(ityp) - mitosis_duration)
		    dVdt = c_rate*cp%V*metab
	    endif
    else
	    if (use_constant_divide_volume) then
		    dVdt = 0.5*metab*Vdivide0/(cp%divide_time  - mitosis_duration)
	    else
		    ityp = cp%celltype
		    r_mean = 0.5*Vdivide0/(divide_time_mean(ityp) - mitosis_duration)
		    dVdt = r_mean*metab
	    endif
    endif
endif
end function


!-----------------------------------------------------------------------------------------
! New version
! Should one daughter replace the parent cell in cell_list (incrementing Ncells by 1), 
! or should the two daughters add to the cell_list (incrementing Ncells by 2)?
! Increment by 1, remove squeezer (we do not want to reuse the slot in cell_list)
!-----------------------------------------------------------------------------------------
subroutine divider(kcell0, nnew, newstate, ok)
integer :: kcell0, nnew, newstate
logical :: ok
integer :: kcell1,kcell2, ityp, nbrs0, im, imax, ipdd
real(REAL_KIND) :: R, c(3), cfse0, cfse2, V0, Tdiv, gfactor, dVdt, fg(4)
type(cell_type), pointer :: cp1, cp2
type(cycle_parameters_type), pointer :: ccp
integer :: kpar = 0

ok = .true.
!if (nnew == 1) then
	kcell1 = kcell0
!	nlist = nlist + 1
!	write(nflog,*) 'nnew=1: nlist = ',nlist
!elseif (nnew == 2) then
!	nlist = nlist + 1
!!	write(nflog,*) 'nnew=2: nlist = ',nlist
!	if (nlist > MAX_NLIST) then
!		ok = .false.
!		call logger('Error: Maximum number of cells MAX_NLIST has been exceeded.  Increase and rebuild.')
!		return
!	endif
!	kcell1 = nlist
!endif
ityp = 1
ccp => cc_parameters(ityp)
ndivided = ndivided + 1
if (colony_simulation) then
    cp1 => ccell_list(kcell1)
else
	cp1 => cell_list(kcell1)
!    if (kcell1 == 9) then
!        write(*,'(a,2i6,e12.3)') 'divider: ',istep,kcell1, cell_list(kcell1)%Psurvive
!    endif
!	if (cp1%Psurvive >= 0) then
!	    write(*,'(a,2i6,e12.3)') 'divider: kcell1, Psurvive: ',istep,kcell1,cp1%Psurvive
!	    stop
!	endif
endif
!if (kcell0 == 363) write(nflog,'(a,i6,L4,2f8.3)') 'divider: kcell0, IRad, tirradiated, tnow: ',kcell0, cp1%irradiated,t_irradiation/3600, tnow/3600

cp1%phase = G1_phase
cp1%state = newstate
cp1%generation = cp1%generation + 1
cp1%rad_state = 0
V0 = cp1%V/2
cp1%V = V0
cp1%birthtime = tnow
!cp1%divide_volume = get_divide_volume(ityp,V0,Tdiv, gfactor)
!cp1%divide_time = Tdiv
!cp1%fg = gfactor
!call set_divide_volume(kcell1, V0)
kcell_now = kcell1
cp1%mitosis_duration = get_mitosis_duration()
call set_divide_volume(cp1, V0)
!dVdt = cp1%dVdt
!cp1%dVdt = dVdt/cp1%fg
!if (use_metabolism) then	! Fraction of I needed to divide = fraction of volume needed to divide NOT USED
!	cp1%metab%I2Divide = get_I2Divide(cp1)
!	cp1%metab%Itotal = 0
!endif
! Set cell's mitosis duration as a Gaussian rv
!R = par_rnor(kpar)	! N(0,1)
!cp1%mitosis_duration = (1 + mitosis_std*R)*ccp%T_M
cp1%mitosis = 0
cfse0 = cp1%CFSE
!cp1%CFSE = generate_CFSE(cfse0/2)
cfse2 = cfse0 - cp1%CFSE


#if 0
! Halve drug levels - OK for normal drugs?
! Is this the right thing to do??  Concentration in each cell after mitosis should equal conc at mitosis!!
! This raises the question: do IC concentrations reflect changing cell volume??
!
!do ipdd = 0,1
do ipdd = 0,0
	if (chemo(DRUG_A + 3*ipdd)%used) then
!		if (drug(ipdd+1)%phase_dependent) then
!			imax = 1
!		else
!			imax = 2
!		endif
        imax = 1
		do im = 0,imax
			cp1%Cin(DRUG_A + 3*ipdd + im) = cp1%Cin(DRUG_A + 3*ipdd + im)/2
		enddo
	endif
enddo
#endif

cp1%drug_tag = .false.
cp1%G2_M = .false.
cp1%Iphase = .true.
cp1%progress = 0
cp1%totMis = 0

ndoublings = ndoublings + 1
doubling_time_sum = doubling_time_sum + tnow - cp1%t_divide_last
cp1%t_divide_last = tnow

! Jaiswal
cp1%CC_act = 0	! CC_act0
!cp1%ATR_act = 0	! let daughter cells inherit parent's ATM, ATR
!cp1%ATM_act = 0
if (use_cell_kcc_dependence) cp1%Kcc = get_Kcc(kmccp,CC_tot,CC_threshold_factor,cp1%fg(G2_phase)*ccp%T_G2/3600)
!write(nflog,'(a,i6,f8.3)') 'divider kcell1, Kcc: ',kcell1,cp1%kcc
!cp1%irradiated = .false.
cp1%irradiated = (tnow >= t_irradiation)
!if (is_radiation .and. use_SF .and. .not. allow_second_mitosis) return   ! in this case there is no need to actually have the cell divide
cp1%DSB(NHEJslow,:) = cp1%DSB(NHEJslow,:)/2
cp1%DSB(NHEJfast,:) = 0
cp1%DSB(HR,:) = 0
cp1%DSB(TMEJ,:) = 0

! Second cell
!if (ngaps > 0) then
!    kcell2 = gaplist(ngaps)
!    ngaps = ngaps - 1
!else
	!nlist = nlist + 1
	!if (nlist > MAX_NLIST) then
	!	ok = .false.
	!	call logger('Error: Maximum number of cells MAX_NLIST has been exceeded.  Increase and rebuild.')
	!	return
	!endif
	nlist = nlist + 1
	kcell2 = nlist
!endif
Nsecond = Nsecond + 1
if (colony_simulation .and. kcell2 > nColonyMax) then
	ok = .false.
	call logger('Error: Maximum number of colony cells nColonyMax has been exceeded.  Increase and rebuild.')
	return
endif
ncells = ncells + 1
!write(*,*) 'Second cell: nlist, ncells = ',nlist,ncells
ityp = cp1%celltype
ccp => cc_parameters(ityp)
ncells_type(ityp) = ncells_type(ityp) + 1
ncells_mphase = ncells_mphase - 1
if (colony_simulation) then
    cp2 => ccell_list(kcell2)
else
	cp2 => cell_list(kcell2)
endif
cp2 = cp1
!cp2%ATP_tag = .false.
!cp2%GLN_tag = .false.
!if (cp1%ID == 1) then
!    write(*,*) 'divider: ID=1: N_PL,N_CH1,N_Ch2: ',cp2%N_PL,cp2%N_Ch1,cp2%N_Ch2
!    stop
!endif

! These are the variations from cp1
!cp2%divide_volume = get_divide_volume(ityp,V0,Tdiv, gfactor)
!cp2%divide_time = Tdiv
!cp2%fg = gfactor
!call set_divide_volume(kcell2, V0)
!if (kcell1 <= 10) write(*,*) 'divided: ',kcell1, kcell2,ncells

! Set cell's mitosis duration as a Gaussian rv
!R = par_rnor(kpar)	! N(0,1)
!cp2%mitosis_duration = (1 + mitosis_std*R)*ccp%T_M
cp2%mitosis_duration = get_mitosis_duration()
kcell_now = kcell2
call set_divide_volume(cp2, V0)
!cp2%dVdt = dVdt/cp2%fg
!if (use_metabolism) then	! Fraction of I needed to divide = fraction of volume needed to divide
!    cp2%G1_time = tnow + (cp2%metab%I_rate_max/cp2%metab%I_rate)*cp2%fg*ccp%T_G1
!    cp2%G1_time = tnow + (cp2%metab%I_rate_max/cp2%metab%I_rate)*ccp%T_G1
!    cp1%G1_time = tnow + (max_growthrate(ityp)/cp1%dVdt)*ccp%T_G1    ! time spend in G1 varies inversely with dV/dt
!	cp2%ATP_rate_factor = get_ATP_rate_factor()
!else
!	cp2%G1_time = tnow + (max_growthrate(ityp)/cp2%dVdt)*cp2%fg*ccp%T_G1    ! time spend in G1 varies inversely with dV/dt
!	cp2%G1_time = tnow + (max_growthrate(ityp)/cp2%dVdt)*ccp%T_G1    ! time spend in G1 varies inversely with dV/dt
!endif
!cp2%ATP_rate_factor = get_ATP_rate_factor()
!cp2%G1_time = tnow + (max_growthrate(ityp)/cp2%dVdt)*cp2%fg*ccp%T_G1    ! time spend in G1 varies inversely with dV/dt
cp2%CFSE = cfse2
if (cp2%radiation_tag) then
	Nradiation_tag(ityp) = Nradiation_tag(ityp) + 1
endif
!cp2%DSB = 0
!cp2%totDSB0 = 0
if (use_cell_kcc_dependence) cp2%Kcc = get_Kcc(kmccp,CC_tot,CC_threshold_factor,cp2%fg(G2_phase)*ccp%T_G2/3600)
!write(nflog,'(a,i6,f8.3)') 'divider kcell2, Kcc: ',kcell2,cp2%kcc
!cp2%Psurvive = 0
!if (colony_simulation) write(*,'(a,i6,2e12.3)') 'new cell: ',kcell2,cp2%V,cp2%divide_volume
if (cp1%rad_state == G1_phase) then
    ng11 = ng11 + 2
else
    ng12 = ng12 + 2
endif
end subroutine

#if 0
!----------------------------------------------------------------------------------
! Makes a slight modification to the Michaelis-Menten function to create a
! "soft landing" as C -> 0
! f1(C) = (C-d)/(C0 + C-d)  is a shifted version of the MM curve
! f0(C) = kC^2             is a function with derivative -> 0 as C -> 0
! At C=e, we want f0(e) = f1(e), and f0'(e) = f1'(e)
! =>
! ke^2 = (e-d)/(C0 + e-d)
! 2ke = C0/(Co + e-d)^2
! => e/2 = (e-d)(C0 + e-d)/C0
! Set x = e-d
! C0(x+d) = 2x(C0+x)
! => x = e-d = (sqrt(Co^2 + 8dC0) - C0)/4
! k = (e-d)/(e^2(C0 + e-d))
! We fix d (as small as possible, by trial and error) then deduce e, k.
! Note: This has really been superceded by the option of a Hill function with N = 2.
!----------------------------------------------------------------------------------
subroutine AdjustMM
real(REAL_KIND) :: deltaC, C0, C1

C0 = chemo(OXYGEN)%MM_C0
if (MM_THRESHOLD > 0) then
	deltaC = MM_THRESHOLD
	C1 = deltaC + (sqrt(C0*C0 + 8*C0*deltaC) - C0)/4
	ODEdiff%k_soft = (C1-deltaC)/(C1*C1*(C0+C1-deltaC))
	ODEdiff%C1_soft = C1
	ODEdiff%deltaC_soft = deltaC
else
	ODEdiff%k_soft = 0
	ODEdiff%C1_soft = 0
	ODEdiff%deltaC_soft = 0
endif
!write(logmsg,'(a,4e12.4)') 'AdjustMM: C0, deltaC, C1, k: ',C0, ODEdiff%deltaC_soft, ODEdiff%C1_soft, ODEdiff%k_soft
!call logger(logmsg)
end subroutine
#endif

!----------------------------------------------------------------------------------
! This is used to adjust a cell's growth rate to introduce some random variability
! into divide times.
!----------------------------------------------------------------------------------
function get_growth_rate_factor() result(r)
real(REAL_KIND) :: r
real(REAL_KIND) :: dr = 0.2
integer :: kpar = 0

r = 1 + (par_uni(kpar) - 0.5)*dr
end function

!----------------------------------------------------------------------------------
! This is used to adjust a cell's ATP rate to introduce some random variability
! into transitions to no-growth and death.
!----------------------------------------------------------------------------------
function get_ATP_rate_factor() result(r)
real(REAL_KIND) :: r
real(REAL_KIND) :: dr = 0.2		! was 0.2
integer :: kpar = 0

r = 1 + (par_uni(kpar) - 0.5)*dr
end function

!-----------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------
subroutine output_DSBs(tIR)
real(REAL_KIND) :: tIR
real(real_KIND) :: totDSB(3,2), Pmit(2), PS, totPS
integer :: kcell, i, j, k, cnt
type(cell_type), pointer :: cp

totDSB = 0
totPS = 0
cnt = 0		! count EVALUATED cells
do kcell = 1,nlist
	cp => cell_list(kcell)
	if (cp%state == EVALUATED) cnt = cnt + 1
!	write (nflog,'(i4,2(3f6.1,2x))') kcell,((cp%DSB(j,i),j=1,3),i=1,2)
	do i = 1,2
		do j = 1,3
			totDSB(j,i) = totDSB(j,i) + cp%DSB(j,i)
		enddo
		Pmit(i) = exp(-mitRate(i)*sum(cp%DSB(:,i)))
	enddo
	PS = Pmit(1)*Pmit(2)
	totPS = totPS + PS
enddo
totDSB = totDSB/nlist
!write(nflog,'(a,f8.3,2x,i5,2x,2(3f8.2,2x),2f10.2,e12.3)') 'tIR: ',tIR,cnt,((totDSB(j,i),j=1,3),i=1,2),sum(totDSB(:,1)),sum(totDSB(:,2)),totPS/nlist
end subroutine

end module
