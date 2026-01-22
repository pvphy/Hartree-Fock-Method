module array
    implicit none
    double precision, allocatable,dimension(:)::mi,th,ph,rwork,evl_s,n_i,s_x,s_y,s_z,n_i_up,n_i_dn,delta_bi
      double precision, allocatable,dimension(:)::                      n_old, sx_old, sy_old, sz_old
    integer,dimension(:),allocatable::x(:),y(:),tag(:),phase
    complex*16,allocatable:: h(:,:),bb(:,:),work(:),mat(:,:),h_(:,:)
    double precision::nsum_t(1600),nn1(1600),ee1(1600),e_2(1600)

    complex*16,allocatable::mat_1(:,:),mat_2(:,:),mat_3(:,:),vec(:) 
    complex*16,allocatable::mat_4(:,:),mat_5(:,:),mat_6(:,:) 

	!complex*16,allocatable,dimension(:,:):: h3,h1,h4,h2
    complex*16,allocatable::mat_1_up(:,:),mat_2_up(:,:),mat_3_up(:,:)
    complex*16,allocatable::mat_4_up(:,:),mat_5_up(:,:),mat_6_up(:,:)
    complex*16,allocatable::mat_4_down(:,:),mat_5_down(:,:),mat_6_down(:,:)
    complex*16,allocatable::mat_1_down(:,:),mat_2_down(:,:),mat_3_down(:,:),mat_temp(:,:),mat_temp_down(:,:)
end module array

module global  
        implicit none  
        double precision::t,ua,ub,uc,mu,m_sum,e_sum,u,esum_t,m1,ph1,th1,nsum,e,s_f,s_f1,s_f2,dlt,delta_bi_sum
        double precision::lambda,sx_i_sx_j,sy_i_sy_j,sz_i_sz_j,t_bi,t_ni_a,t_ni_b,t_ni,e_ni,e_o,kappa
        integer::nos,unit_cells,dim,nos_ni,nos_bi
        integer::i_1,i_2,i_3,k_x,k_y,b1,d,ie,sigma,a1,lx1,ly1,jx,jy,lx,ly,nx,ny,dkx,dky
        complex*16::ch_no

endmodule global

program main
    use array
    use global
    use mtmod
    implicit none
    integer::seed,count1,flag1,i
    double precision::temp,get_mu_s,de,ep,ec,s,dn,ds,dm
    double precision::inpt,filling,fill_inpt,nii,npp,dnn,alpha

    open(8,file='input.dat',status='unknown')
    do i=1,10
        read(8,*)inpt
        if (i.eq.1) seed=int(inpt)
        if (i.eq.2) d=int(inpt)
        if (i.eq.3) t_bi=dble(inpt)
        if (i.eq.4) t_ni=dble(inpt)
        if (i.eq.5) e_ni=dble(inpt)
        if (i.eq.6) e_o=dble(inpt)
        if (i.eq.7) u=dble(inpt)
        if (i.eq.8) dlt=dble(inpt)
        if (i.eq.9) fill_inpt=dble(inpt)
        if (i.eq.10) kappa=dble(inpt)

    end do
    close(8)
    
    call sgrnd(seed)
    unit_cells=(d/2)**2   
    nos=4*(unit_cells)
    dim=2*nos  
    nos_ni=nos/4
    nos_bi=nos/4
    filling=fill_inpt*dim 

    allocate(x(nos),y(nos),h((dim),(dim)),tag(nos),phase(nos))
    allocate(n_old(nos_ni), sx_old(nos_ni), sy_old(nos_ni), sz_old(nos_ni))
   
    allocate(evl_s(2*nos))
    allocate(n_i((nos)))
    allocate(s_x((nos)))
    allocate(s_y((nos)))
    allocate(s_z((nos)))
    allocate(n_i_up((nos)))
    allocate(n_i_dn((nos)))
    
    print*,'seed______________________=',seed
    print*,'d/2 unit cells along x y z=',d    
    print*,'unit_cells________________=',unit_cells
    print*,'sites_____________________=',nos
    print*,'Ni_sites__________________=',nos_ni
    print*,'Matrix dim________________=',dim,'X',dim
    print*,'Bi-O hopping______________=',t_bi
    print*,'Ni-O hopping______________=',t_ni   
    print*,'onsite enegy Ni___________=',e_ni    
    print*,'onsite enegy O____________=',e_o
    print*,'U_________________________=',u
    print*,'elastic constt____________=',kappa
    print*,'filling___________________=',filling

    temp=1e-06

    alpha=0.1
    call lattice_labeling
    call initial_parameter
    do i=1,nos_ni
        write(86,*)i,n_i(i),s_x(i),s_y(i),s_z(i)
    enddo       
    call matgen_Ni_O_sys
    call matgen_Bi_O_sys
    call diagonalization(h,2)
    mu=get_mu_s(filling,temp)  
    print*,mu
    call output_parameter(temp) 
    call energy_cal(temp)
    Ep=esum_t
    count1 = 0
    flag1  = 0
    print*,ep
    do while (flag1 == 0)

        count1 = count1 + 1


        n_old  = n_i
        sx_old = s_x
        sy_old = s_y
        sz_old = s_z


        call matgen_Ni_O_sys
        call matgen_Bi_O_sys
        call diagonalization(h,2)

        mu = get_mu_s(filling,temp)
        call energy_cal(temp)
        call output_parameter(temp) 
        Ec = esum_t
        de = Ec - Ep
        print*,de,ep,ec
        do i = 1, nos_ni
            n_i(i) = alpha*n_i(i) + (1.d0-alpha)*n_old(i)
            s_x(i) = alpha*s_x(i) + (1.d0-alpha)*sx_old(i)
            s_y(i) = alpha*s_y(i) + (1.d0-alpha)*sy_old(i)
            s_z(i) = alpha*s_z(i) + (1.d0-alpha)*sz_old(i)
        enddo
        dm = 0.d0
        do i = 1, nos_ni
            dm = max(dm, abs(n_i(i) - n_old(i)))
            dm = max(dm, abs(s_x(i) - sx_old(i)))
            dm = max(dm, abs(s_y(i) - sy_old(i)))
            dm = max(dm, abs(s_z(i) - sz_old(i)))
        enddo

        write(94,*) count1, Ec, de, dm
        flush(94)

        if ( dm < 1d-8 .and. abs(de).lt.1d-10 ) then
            flag1 = 1
            call output_parameter(temp) 
            do i=1,nos_ni
                write(500,*)i,n_i(i),s_x(i),s_y(i),s_z(i)!,n_i_up(i),n_i_dn(i) 
                write(501,*)i,sqrt(s_x(i)*s_x(i)+s_y(i)*s_y(i)+s_z(i)*s_z(i)) 
            enddo 
            call matgen_Ni_O_sys 
            call matgen_Bi_O_sys 
            call diagonalization(h,2) 
            mu=get_mu_s(filling,temp) 
            call dos 
            call proj_dos(temp) 
            call occupation(temp)
        else
            Ep = Ec
            
        endif

        if (count1 > 5000) then
            write(*,*) "SCF NOT CONVERGED"
            exit
        endif

    enddo


    
end program main

subroutine lattice_labeling
    use global
    use array
    implicit none
    integer::ix,iy,count1,count2,i1,l,i

    phase=0
    i=-3
    do iy=1,d
        do ix=1,d
            if((mod(iy,2).ne.0).and.(mod(ix,2).ne.0))then   

                i=i+4
                x(i)=ix                     !Ni
                y(i)=iy
                tag(i)=1
                phase(i)=0

                x(i+1)=ix+1                 !Ox
                y(i+1)=iy
                tag(i+1)=2

                x(i+2)=ix                   !Oy
                y(i+2)=iy+1
                tag(i+2)=3


                x(i+3)=ix+1                  !Bi
                y(i+3)=iy+1
                tag(i+3)=4
                phase(i+3)=1

            endif
        enddo
    enddo

    l=0
    count1=1       !xy 
    count2=1       !z dir

    do i=1,nos
       if (tag(i).eq.4)then
          l=l+1
          phase(i)=phase(i)*((-1)**(l+1))*count1*count2
          if(mod(l,d/2).eq.0)count1=count1*(-1) 
        end if
    end do


    do i1=1,nos     
        if(tag(i1)==1)then

            write(12,*) i1,x(i1),y(i1),phase(i1)
            flush(12)
        endif
        if((tag(i1)==2).or.(tag(i1)==3))then
            write(13,*) i1,x(i1),y(i1),tag(i1),phase(i1)
            flush(13)
        endif

        if(tag(i1)==4)then
            write(14,*) i1,x(i1),y(i1),tag(i1),phase(i1)
            flush(14)  
        endif        
    enddo

endsubroutine lattice_labeling

subroutine matgen_Ni_O_sys
    use array
    use global
    implicit none
    integer::l,k,xi,yi,zi,xd,yd,zd,a,b,i
    h=complex(0.0d0,0.0d0)
    i=0
    do l=1,nos
        if(tag(l).eq.1) then

            xi=1
            yi=1
            xd=1
            yd=1
            if(x(l).eq.d) xi=-d+1
            if(y(l).eq.d) yi=-d+1
     

            if(x(l).eq.1) xd=-d+1
            if(y(l).eq.1) yd=-d+1
  

            do k=1,nos
                if((tag(k).eq.2).or.((tag(k).eq.3)))then
                    if(tag(k).eq.2) t_ni_a=t_ni*(1.0d0)
                    if(tag(k).eq.3) t_ni_a=-t_ni*(1.0d0)

                    if((x(k).eq.(x(l)+xi)).and.(y(k).eq.y(l)))then  
                        a=2*l-1
                        b=2*k-1
                        h(a,b)=t_ni_a;h(b,a)=t_ni_a
                        h(a+1,b+1)=t_ni_a;h(b+1,a+1)=t_ni_a


                        h(b,b)=e_o;h(b+1,b+1)=e_o
                    endif
        
                    if((x(k).eq.(x(l)-xd)).and.(y(k).eq.y(l)))then  
                        a=2*l-1
                        b=2*k-1
                        h(a,b)=t_ni_a;h(b,a)=t_ni_a
                        h(a+1,b+1)=t_ni_a;h(b+1,a+1)=t_ni_a
                        h(b,b)=e_o;h(b+1,b+1)=e_o
                    endif
        
                    if((x(k).eq.x(l)).and.(y(k).eq.(y(l)+yi)))then  
                        a=2*l-1
                        b=2*k-1
                        h(a,b)=t_ni_a;h(b,a)=t_ni_a
                        h(a+1,b+1)=t_ni_a;h(b+1,a+1)=t_ni_a
                        h(b,b)=e_o;h(b+1,b+1)=e_o

                    endif
        
                    if((x(k).eq.x(l)).and.(y(k).eq.(y(l)-yd)))then  
                        a=2*l-1
                        b=2*k-1
                        h(a,b)=t_ni_a;h(b,a)=t_ni_a
                        h(a+1,b+1)=t_ni_a;h(b+1,a+1)=t_ni_a

                        h(b,b)=e_o;h(b+1,b+1)=e_o
                    endif
        
        
                endif

            enddo
        endif
    enddo

    call matgen_mf_u


endsubroutine matgen_Ni_O_sys

subroutine matgen_mf_u
    use array
    use global
    use mtmod
    implicit none
    integer::l,a,b,i
    i=0
    do l=1,nos
        if(tag(l).eq.1)then
            i=i+1
            a=2*l-1
            b=2*l-1
           
            h(a,b)=(u/2.0d0)*((-(s_z(i))*2.0d0)+n_i(i))+e_ni
            h(a,b+1)=(u/2.0d0)*complex(((-s_x(i))*2.0d0),(s_y(i))*2.0d0)
            h(a+1,b)=conjg(h(a,b+1))
            h(a+1,b+1)=(u/2.0d0)*(((s_z(i))*2.0d0)+n_i(i))+e_ni

        endif
    enddo



endsubroutine matgen_mf_u

subroutine matgen_Bi_O_sys
    use array
    use global
    implicit none
    integer::l,k,xi,yi,zi,xd,yd,zd,a,b,i,dx,dy,i1,j1
    i=0
    do l=1,nos
        if(tag(l).eq.4) then
            i=i+1

            if(phase(l).eq.1) t=t_bi*(1.0d0+dlt)
            if(phase(l).eq.-1) t=t_bi*(1.0d0-dlt)
           
            xi=1
            yi=1
            
            xd=1
            yd=1
            

            if(x(l).eq.d) xi=-d+1
            if(y(l).eq.d) yi=-d+1
            

            do k=1,nos
                if((tag(k).eq.2).or.((tag(k).eq.3)))then
                    
                    if((x(k).eq.(x(l)+xi)).and.(y(k).eq.(y(l))))then  !z
                        a=2*l-1
                        b=2*k-1
                        h(a,b)=t;h(b,a)=t
                        h(a+1,b+1)=t;h(b+1,a+1)=t
         
                    endif

                    if((x(k).eq.(x(l)-xd)).and.(y(k).eq.(y(l))))then  !z
                        a=2*l-1
                        b=2*k-1 
                        h(a,b)=t;h(b,a)=t
                        h(a+1,b+1)=t;h(b+1,a+1)=t
                        !print*,k,l
                    endif

                    if((x(k).eq.(x(l))).and.(y(k).eq.(y(l)-yd)))then  !z
                        a=2*l-1
                        b=2*k-1
                        h(a,b)=t;h(b,a)=t
                        h(a+1,b+1)=t;h(b+1,a+1)=t
                        !print*,k,l
                    endif

                    if((x(k).eq.(x(l)).and.(y(k).eq.(y(l)+yi))))then  !z
                        a=2*l-1
                        b=2*k-1
                        h(a,b)=t;h(b,a)=t
                        h(a+1,b+1)=t;h(b+1,a+1)=t
                        !print*,k,l
                    endif


                endif
            enddo
        endif
    enddo

    delta_bi_sum=0.0d0
    do l=1,nos_bi

        delta_bi_sum=delta_bi_sum+4.0d0*0.50d0*kappa*dlt*dlt
    end do
    i1=0

    ! st_sum=0.0d0
    ! do l=1,nos
    !     if(tag(l).eq.4) then
    !         i1=i1+1
    !         j1=0
    !         do k=1,nos
    !             if(tag(k).eq.4) then
    !                 j1=j1+1
                    
    !                 dx = abs(x(l) - x(k))
    !                 dx = min(dx, d - dx)

    !                 dy = abs(y(l) - y(k))
    !                 dy = min(dy, d - dy)

    !                 if ( (dx == 2 .and. dy == 0) .or. &
    !                     (dx == 0 .and. dy == 2) ) then
    !                     !  print*,l,k,delta_bi(i1),delta_bi(j1)
    !                     st_sum = st_sum + Jc*delta_bi(i1)*delta_bi(j1)

    !                 endif
    !             endif
    !         enddo
    !     endif
    ! end do
    do l=1,dim
        do k=1,dim

            if(h(l,k).ne.conjg(h(k,l))) print*,l,k,'not hermitian'
        enddo
    enddo 
endsubroutine matgen_Bi_O_sys


subroutine diagonalization(h_temp,flag_diag)
    use array
    use global
    implicit none
    integer::lda,lwmax,info,lwork,flag_diag
    complex*16::h_temp(2*nos,2*nos)

    allocate(rwork(3*(2*nos)-2),work(2*(2*nos)-1))
    lda=(2*nos)
    lwmax=(2*nos)
    lwork=(2*(2*nos)-1)
    evl_s=0.0d0

    if(flag_diag==1)then
       call zheev('n','u',2*nos,h_temp,lda,evl_s,work,lwork,rwork,info)
    endif

    if(flag_diag==2)then
       call zheev('v','u',2*nos,h_temp,lda,evl_s,work,lwork,rwork,info)
    endif

    if(info.ne.0)then
        print*,'algorithm failed'  
    endif 
   
    ! do i=1,2*nos
    !     write(726,*) i, evl_s(i)
    ! enddo
    
    deallocate(rwork,work)  
endsubroutine diagonalization


subroutine rannum(r)
    use mtmod
    implicit none
    double precision::r
    r=grnd()
    return
endsubroutine rannum

double precision function get_mu_s(fill,temp2)
    use array
    use global
    implicit none
    double precision::f,fL2,fR,mR,mL,m_d,temp2
    double precision::fill
    integer::i,j
    mR = maxval(evl_s)       !right-side chemical potential
    fr=0.0d0
    do i=1,(2*nos)
        fr=fr+(1.0d0/(exp((evl_s(i)-mR)/Temp2)+1.0d0))
    end do

    mL = minval(evl_s)       !left-side chemical potential
    fL2=0.0d0

    do i=1,(2*nos)
        fL2=fL2+(1.0d0/(exp((evl_s(i)-mL)/Temp2)+1.0d0))
    end do

    m_d = 0.5d0*(mL+mR)    !middle chemical potential
    f=0.0d0
    
    do i=1,(2*nos)
        f=f+(1.0d0/(exp((evl_s(i)-m_d)/Temp2)+1.0d0))
    end do     
    !print*,f,fill
    do while(abs(f-fill).ge.1e-8)
        m_d = 0.5d0*(mL+mR)
        f=0.0d0
        do i=1,(2*nos)
            f=f+(1.0d0/(exp((evl_s(i)-m_d)/Temp2)+1.0d0))
        end do
        if(f.gt.fill)then
            !if middle filling is above target, make it the new right bound.
            mR = m_d
            fR = f
        elseif(f.lt.fill)then
            !if middle filling is below target, make it the new left bound.
            mL = m_d
            fR = f
        endif
    enddo
        
    !Return the middle value
    get_mu_s = m_d
    return
end function get_mu_s

subroutine energy_cal(temp2)
    use array
    use global
    implicit none
    doubleprecision::temp2,esum
    integer::i
    esum=0.0d0

    do i=1,dim
        esum=esum+(evl_s(i)/(1.0d0+(exp((evl_s(i)-mu)/temp2))))
    enddo   
    
    esum_t=esum+delta_bi_sum
endsubroutine energy_cal

subroutine output_parameter(temp2)
    use global
    use array
    implicit none
    doubleprecision::fermi_fn,temp2
    complex*16::ni_up,ni_dn,s_x_sum,s_y_sum
    integer::i,j,l
    s_x=0.0d0
    s_y=0.0d0
    n_i=0.0d0
    s_z=0.0d0
    n_i_up=0.0d0
    n_i_dn=0.0d0
    l=0
    do i=1,nos
        if (tag(i).eq.1)then
            l=l+1
            ni_up=0.0d0
            ni_dn=0.0d0
            s_x_sum=0.0d0
            s_y_sum=0.0d0

            do j=1,dim
            
                fermi_fn=(1/(1.0d0+(exp((evl_s(j)-mu)/temp2))))

                ni_up=ni_up+(h(2*i-1,j)*conjg(h(2*i-1,j))*fermi_fn)
            
                ni_dn=ni_dn+(h(2*i,j)*conjg(h(2*i,j))*fermi_fn)
            
                s_x_sum=s_x_sum+((conjg(h(2*i-1,j))*h(2*i,j)+(h(2*i-1,j))*conjg(h(2*i,j)))*fermi_fn)
            
                s_y_sum=s_y_sum+(((conjg(h(2*i-1,j))*h(2*i,j)-(h(2*i-1,j))*conjg(h(2*i,j)))*fermi_fn)/(dcmplx(0.0d0,1.0d0)))
            enddo
        
            s_x(l)=real(s_x_sum)/2
            s_y(l)=real(s_y_sum)/2
            s_z(l)=real(ni_up-ni_dn)/2
            n_i(l)=real(ni_up+ni_dn)
            ! n_i_up(l)=ni_up
            ! n_i_dn(l)=ni_dn
        endif

    enddo      
endsubroutine output_parameter

subroutine initial_parameter
   use mtmod
   use global
   use array
   implicit none
   doubleprecision::s_x_i,s_y_i,s_z_i,n_i_i
   integer::i,j
   do i=1,nos_ni
        call rannum(n_i_i)
        call rannum(s_x_i)
        call rannum(s_y_i)
        call rannum(s_z_i)
        
        n_i(i)=n_i_i
        s_x(i)=s_x_i
        s_y(i)=s_y_i
        s_z(i)=s_z_i
   enddo

endsubroutine initial_parameter



subroutine dos
    use array
    use global
    implicit none
    double precision::pi,eta_,wmin,wmax,dw,w
    integer::nwp,j

    pi=4.0*atan(1.0)
    wmin=-20
    wmax=20
    nwp=2000
    dw=abs(wmax-wmin)/nwp
    w=wmin
    eta_=0.0250d0

    do ie=1,nwp!no of interval bw bandwitdh of e	
        w=w+dw
        nsum=0.0d0

        do j=1,2*nos
           nsum=nsum+((eta_/pi)/((w-(evl_s(j)-mu))**2+((eta_)**2)))
        enddo
   
        write(200,*) w,nsum/(2*nos)
        flush(200)
    enddo  
           
endsubroutine dos

subroutine s_xy_corr_b_c(temp2)
    use global
    use array
    implicit none
    integer::j1,l
    doubleprecision::c_i_dn_cdag_i_up,c_j_dn_cdag_j_up,c_i_dn_cdag_j_up,c_i_up_cdag_i_dn,cdag_i_dn_c_j_up 
    double precision::cdag_i_up_c_j_up,cdag_i_dn_c_j_dn,cdag_i_up_c_j_dn,c_i_up_cdag_j_dn,c_j_up_cdag_j_dn
    doubleprecision::c_i_up_cdag_j_up,fermi_fn,sx1,sx2,sx3,sx4,temp2
      integer::i,j

    sx_i_sx_j=0.0d0
    sy_i_sy_j=0.0d0
    do i=1,nos
    do j=1,nos
        if(i==j)then
        if((mod((x(i)+y(i)),2).ne.0).and.(mod((x(j)+y(j)),2).ne.0))then  ! b & c 
                    
            
        c_i_dn_cdag_i_up=0.0d0
        c_j_dn_cdag_j_up=0.0d0
        c_i_dn_cdag_j_up=0.0d0
        c_i_up_cdag_i_dn=0.0d0
        c_i_up_cdag_j_up=0.0d0
        c_j_up_cdag_j_dn=0.0d0
        c_i_up_cdag_j_dn=0.0d0
        cdag_i_up_c_j_dn=0.0d0
        cdag_i_dn_c_j_dn=0.0d0
        cdag_i_up_c_j_up=0.0d0
        cdag_i_dn_c_j_up=0.0d0


        do l=1,2*nos

            fermi_fn=(1/(1.0d0+(exp((evl_s(l)-mu)/temp2))))

            c_i_dn_cdag_i_up=c_i_dn_cdag_i_up+((h(2*i,l))*conjg(h(2*i-1,l)))*(1-fermi_fn)   !1

            c_j_dn_cdag_j_up=c_j_dn_cdag_j_up+((h(2*j,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)  !2

            c_i_dn_cdag_j_up=c_i_dn_cdag_j_up+((h(2*i,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)   !3

            c_i_up_cdag_i_dn=c_i_up_cdag_i_dn+((h(2*i-1,l))*conjg(h(2*i,l)))*fermi_fn    !4

            c_i_up_cdag_j_up=c_i_up_cdag_j_up+((h(2*i-1,l))*conjg(h(2*j-1,l)))*fermi_fn   !6

            c_j_up_cdag_j_dn=c_j_up_cdag_j_dn+((h(2*j-1,l))*conjg(h(2*j,l)))*fermi_fn     !9

            c_i_up_cdag_j_dn=c_i_up_cdag_j_dn+((h(2*i-1,l))*conjg(h(2*j,l)))*fermi_fn     !10

            cdag_i_up_c_j_dn=cdag_i_up_c_j_dn+((h(2*j,l))*conjg(h(2*i-1,l)))*fermi_fn      !5

            cdag_i_dn_c_j_dn=cdag_i_dn_c_j_dn+((h(2*j,l))*conjg(h(2*i,l)))*fermi_fn       !7

            cdag_i_up_c_j_up=cdag_i_up_c_j_up+((h(2*j-1,l))*conjg(h(2*i-1,l)))*fermi_fn   !8

            cdag_i_dn_c_j_up=cdag_i_dn_c_j_up+((h(2*j-1,l))*conjg(h(2*i,l)))*fermi_fn     !11

        enddo

        
        
        sx1=(c_i_dn_cdag_i_up*c_j_dn_cdag_j_up)+(c_i_dn_cdag_j_up*cdag_i_up_c_j_dn)

        sx2=(c_i_up_cdag_i_dn*c_j_dn_cdag_j_up)+(c_i_up_cdag_j_up*cdag_i_dn_c_j_dn)

        sx3=(c_i_dn_cdag_i_up*c_j_up_cdag_j_dn)+(c_i_dn_cdag_j_up*cdag_i_up_c_j_up)

        sx4=(c_i_up_cdag_i_dn*c_j_up_cdag_j_dn)+(c_i_up_cdag_j_dn*cdag_i_dn_c_j_up)

        sx_i_sx_j=sx_i_sx_j+(sx1+sx2+sx3+sx4)*((-1)**(abs(i-j)))

        sy_i_sy_j=sy_i_sy_j+(-sx1+sx2+sx3-sx4)*((-1)**(abs(i-j)))

           endif
           endif
    enddo
enddo

!print*,'Sx_Sx_b_c',sx_i_sx_j !/(nos/2)
!print*,'Sy_Sy_b_c',sy_i_sy_j !/(nos/3)

        
endsubroutine s_xy_corr_b_c	 


subroutine s_xy_corr_a(temp2)
    use global
    use array
    implicit none
    integer::j1,l
    doubleprecision::c_i_dn_cdag_i_up,c_j_dn_cdag_j_up,c_i_dn_cdag_j_up,c_i_up_cdag_i_dn,cdag_i_dn_c_j_up 
    double precision::cdag_i_up_c_j_up,cdag_i_dn_c_j_dn,cdag_i_up_c_j_dn,c_i_up_cdag_j_dn,c_j_up_cdag_j_dn
    doubleprecision::c_i_up_cdag_j_up,fermi_fn,sx1,sx2,sx3,sx4,temp2
      integer::i,j

    sx_i_sx_j=0.0d0
    sy_i_sy_j=0.0d0
    
    do i=1,nos
        if(tag(i).eq.1)then
            do j=1,nos
                if((tag(j).eq.1).and.(i.eq.j))then
                    c_i_dn_cdag_i_up=0.0d0
                    c_j_dn_cdag_j_up=0.0d0
                    c_i_dn_cdag_j_up=0.0d0
                    c_i_up_cdag_i_dn=0.0d0
                    c_i_up_cdag_j_up=0.0d0
                    c_j_up_cdag_j_dn=0.0d0
                    c_i_up_cdag_j_dn=0.0d0
                    cdag_i_up_c_j_dn=0.0d0
                    cdag_i_dn_c_j_dn=0.0d0
                    cdag_i_up_c_j_up=0.0d0
                    cdag_i_dn_c_j_up=0.0d0


                    do l=1,2*nos

                        fermi_fn=(1/(1.0d0+(exp((evl_s(l)-mu)/temp2))))

                        c_i_dn_cdag_i_up=c_i_dn_cdag_i_up+((h(2*i,l))*conjg(h(2*i-1,l)))*(1-fermi_fn)   !1

                        c_j_dn_cdag_j_up=c_j_dn_cdag_j_up+((h(2*j,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)    !2

                        c_i_dn_cdag_j_up=c_i_dn_cdag_j_up+((h(2*i,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)    !3

                        c_i_up_cdag_i_dn=c_i_up_cdag_i_dn+((h(2*i-1,l))*conjg(h(2*i,l)))*(1-fermi_fn)    !4

                        c_i_up_cdag_j_up=c_i_up_cdag_j_up+((h(2*i-1,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)   !6

                        c_j_up_cdag_j_dn=c_j_up_cdag_j_dn+((h(2*j-1,l))*conjg(h(2*j,l)))*(1-fermi_fn)     !9

                        c_i_up_cdag_j_dn=c_i_up_cdag_j_dn+((h(2*i-1,l))*conjg(h(2*j,l)))*(1-fermi_fn)     !10

                        cdag_i_up_c_j_dn=cdag_i_up_c_j_dn+((h(2*j,l))*conjg(h(2*i-1,l)))*fermi_fn      !5

                        cdag_i_dn_c_j_dn=cdag_i_dn_c_j_dn+((h(2*j,l))*conjg(h(2*i,l)))*fermi_fn       !7

                        cdag_i_up_c_j_up=cdag_i_up_c_j_up+((h(2*j-1,l))*conjg(h(2*i-1,l)))*fermi_fn   !8

                        cdag_i_dn_c_j_up=cdag_i_dn_c_j_up+((h(2*j-1,l))*conjg(h(2*i,l)))*fermi_fn     !11

                    enddo

        
                    sx1=(c_i_dn_cdag_i_up*c_j_dn_cdag_j_up)+(c_i_dn_cdag_j_up*cdag_i_up_c_j_dn)

                    sx2=(c_i_up_cdag_i_dn*c_j_dn_cdag_j_up)+(c_i_up_cdag_j_up*cdag_i_dn_c_j_dn)

                    sx3=(c_i_dn_cdag_i_up*c_j_up_cdag_j_dn)+(c_i_dn_cdag_j_up*cdag_i_up_c_j_up)

                    sx4=(c_i_up_cdag_i_dn*c_j_up_cdag_j_dn)+(c_i_up_cdag_j_dn*cdag_i_dn_c_j_up)
                   
           
                    sx_i_sx_j=sx_i_sx_j+(sx1+sx2+sx3+sx4)*(1/4.0d0)*((-1)**(abs(i-j)))
                    sy_i_sy_j=sy_i_sy_j+(-sx1+sx2+sx3-sx4)*(1/4.0d0)*((-1)**(abs(i-j)))

                endif
            enddo
        endif
    enddo

    !print*,'Sx_Sx_a',sx_i_sx_j !/(nos/3)
    !print*,'Sy_Sy_a',sy_i_sy_j !/(nos/3)
endsubroutine s_xy_corr_a

subroutine sz_corr_a(temp2)
    use array
    use global
    implicit none
    integer::j1,l
    doubleprecision::c_i_up_cdag_i_up,c_j_up_cdag_j_up,c_i_dn_cdag_j_up,c_j_dn_cdag_j_dn,cdag_i_dn_c_j_up 
    double precision::cdag_i_up_c_j_up,c_i_dn_cdag_j_dn,cdag_i_up_c_j_dn,c_i_up_cdag_j_dn,c_i_dn_cdag_i_dn
    doubleprecision::c_i_up_cdag_j_up,fermi_fn,sz1,sz2,sz3,sz4,cdag_i_dn_c_j_dn,temp2
  integer::i,j
    sz_i_sz_j=0.0d0
            
    do i=1,nos
        if(tag(i).eq.1)then
            do j=1,nos
                if((tag(j).eq.1).and.(i.eq.j))then
    
                    c_i_up_cdag_i_up=0.0d0
                    c_j_up_cdag_j_up=0.0d0
                    c_i_up_cdag_j_up=0.0d0
                    c_i_dn_cdag_i_dn=0.0d0
                    c_j_dn_cdag_j_dn=0.0d0
                    c_i_dn_cdag_j_up=0.0d0
                    c_i_up_cdag_j_dn=0.0d0
                    c_i_dn_cdag_j_dn=0.0d0
                    cdag_i_up_c_j_up=0.0d0
                    cdag_i_dn_c_j_up=0.0d0
                    cdag_i_up_c_j_dn=0.0d0
                    cdag_i_dn_c_j_dn=0.0d0   

                    do l=1,2*nos

                        fermi_fn=(1/(1.0d0+(exp((evl_s(l)-mu)/temp2))))

                        c_i_up_cdag_i_up=c_i_up_cdag_i_up+((h(2*i-1,l))*conjg(h(2*i-1,l)))*(1-fermi_fn)   !1

                        c_j_up_cdag_j_up=c_j_up_cdag_j_up+((h(2*j-1,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)    !2

                        c_i_up_cdag_j_up=c_i_up_cdag_j_up+((h(2*i-1,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)    !3

                        c_i_dn_cdag_i_dn=c_i_dn_cdag_i_dn+((h(2*i,l))*conjg(h(2*i,l)))*(1-fermi_fn)    !4

                        c_j_dn_cdag_j_dn=c_j_dn_cdag_j_dn+((h(2*j-1,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)   !5

                        c_i_dn_cdag_j_up=c_i_dn_cdag_j_up+((h(2*i,l))*conjg(h(2*j-1,l)))*(1-fermi_fn)     !6

                        c_i_up_cdag_j_dn=c_i_up_cdag_j_dn+((h(2*i-1,l))*conjg(h(2*j,l)))*(1-fermi_fn)     !7

                        c_i_dn_cdag_j_dn=c_i_dn_cdag_j_dn+((h(2*i,l))*conjg(h(2*j,l)))*(1-fermi_fn)      !8

                        cdag_i_up_c_j_up=cdag_i_up_c_j_up+((h(2*j-1,l))*conjg(h(2*i-1,l)))*fermi_fn       !9

                        cdag_i_dn_c_j_up=cdag_i_dn_c_j_up+((h(2*j-1,l))*conjg(h(2*i,l)))*fermi_fn   !10

                        cdag_i_up_c_j_dn=cdag_i_up_c_j_dn+((h(2*j,l))*conjg(h(2*i-1,l)))*fermi_fn     !11

                        cdag_i_dn_c_j_dn=cdag_i_dn_c_j_dn+((h(2*j-1,l))*conjg(h(2*i,l)))*fermi_fn   !12
                    enddo
        
                    sz1=(c_i_up_cdag_i_up*c_j_up_cdag_j_up)+(c_i_up_cdag_j_up*cdag_i_up_c_j_up)
                    
                    sz2=(c_i_dn_cdag_i_dn*c_j_up_cdag_j_up)+(c_i_dn_cdag_j_up*cdag_i_dn_c_j_up)
                    
                    sz3=(c_i_up_cdag_i_up*c_j_dn_cdag_j_dn)+(c_i_up_cdag_j_dn*cdag_i_up_c_j_dn)
                    
                    sz4=(c_i_dn_cdag_i_dn*c_j_dn_cdag_j_dn)+(c_i_dn_cdag_j_dn*cdag_i_dn_c_j_dn)

                    
           
                    sz_i_sz_j=sz_i_sz_j+(sz1-sz2-sz3+sz4)*((-1)**(abs(i-j)))*(1/4.0d0)
        
                endif
            enddo
        endif
    enddo

endsubroutine sz_corr_a

subroutine struc_factor
    use array
    use global
    implicit none
    double precision::pi,m_x,m_y,m_z,mimj,qx,qy,rx,ry,sf_a,sf_b_c
    integer::i,j
    pi=4.0*atan(1.0)
    qx=0.0d0
    qy=0.0d0
    !s_f=0.0d0
    sf_A=0.0d0
    
    do i=1,nos ! nos is no of sites  
        if(tag(i).eq.1)then
            do j=1,nos
                if(tag(j).eq.1)then
                    
                    m_x=(mi(i)*sin(th(i))*cos(ph(i)))*(mi(j)*sin(th(j))*cos(ph(j)))
                    m_y=(mi(i)*sin(th(i))*sin(ph(i)))*(mi(j)*sin(th(j))*sin(ph(j)))
                    m_z=(mi(i)*cos(ph(i)))*(mi(j)*cos(ph(j)))
                    mimj=m_x+m_y+m_z
                    rx=qx*(x(i)-x(j))
                    ry=qy*(y(i)-y(j))
       
                    sf_A=sf_A+exp(cmplx(0.0d0,rx+ry))*(mimj)        

                endif
            enddo
        endif
    enddo
    sf_B_C=0.0d0
    do i=1,nos 
        if((tag(i).eq.2).or.(tag(i).eq.3))then
            do j=1,nos
                if((tag(j).eq.2).or.(tag(j).eq.3))then                  
                    m_x=(mi(i)*sin(th(i))*cos(ph(i)))*(mi(j)*sin(th(j))*cos(ph(j)))
                    m_y=(mi(i)*sin(th(i))*sin(ph(i)))*(mi(j)*sin(th(j))*sin(ph(j)))
                    m_z=(mi(i)*cos(ph(i)))*(mi(j)*cos(ph(j)))
                    mimj=m_x+m_y+m_z
                    rx=qx*(x(i)-x(j))
                    ry=qy*(y(i)-y(j))
                    sf_B_C=sf_B_C+exp(cmplx(0.0d0,rx+ry))*(mimj)        

                endif
            enddo
        endif
    enddo
endsubroutine struc_factor


subroutine proj_dos(temp2)
    use global
    use array
    implicit none
    integer::nwp
    double precision::eta_,wmin,wmax,dw,w,p_dos_a,fermi_fn,p_dos_b,p_dos_c,mat_a,mat_b,mat_c,pi,temp2
      integer::i,j
    pi=4.0*atan(1.0) 
    wmin=-20
    wmax=20
    nwp=2000
    dw=abs(wmax-wmin)/nwp
    w=wmin
    eta_=0.0250d0

    do ie=1,nwp
        
        w=w+dw
        p_dos_a=0.0d0
        p_dos_b=0.0d0
        p_dos_c=0.0d0
        
        
        
        do i=1,nos
            if(tag(i).eq.1)then
                do j=1,2*nos
                    fermi_fn=(1/(1.0d0+(exp((evl_s(j)-mu)/temp2))))
                    mat_a=((h(2*i,j)*conjg(h(2*i,j)))+(h(2*i-1,j)*conjg(h(2*i-1,j))))
                    p_dos_a=p_dos_a+((eta_/pi)/((w-(evl_s(j)-mu))**2+((eta_)**2)))*mat_a
                enddo
            endif
        enddo
        


        do i=1,nos       
            if (tag(i).eq.2)then
                do j=1,2*nos
                    fermi_fn=(1/(1.0d0+(exp((evl_s(j)-mu)/temp2))))
                    mat_b=((h(2*i,j)*conjg(h(2*i,j)))+(h(2*i-1,j)*conjg(h(2*i-1,j))))
                    p_dos_b=p_dos_b+((eta_/pi)/((w-(evl_s(j)-mu))**2+((eta_)**2)))*mat_b
                enddo
            endif
        enddo



        do i=1,nos
            if (tag(i).eq.3)then
                do j=1,2*nos
                    fermi_fn=(1/(1.0d0+(exp((evl_s(j)-mu)/temp2))))
                    mat_c=((h(2*i,j)*conjg(h(2*i,j)))+(h(2*i-1,j)*conjg(h(2*i-1,j))))
                    p_dos_c=p_dos_c+((eta_/pi)/((w-(evl_s(j)-mu))**2+((eta_)**2)))*mat_c
                enddo
            endif
        enddo
        write(300,*)w,p_dos_a/(2*nos),p_dos_b/(2*nos),p_dos_c/(2*nos),(p_dos_a+p_dos_b+p_dos_c)/(2*nos)       
                                    
    enddo 
endsubroutine proj_dos



subroutine occupation(temp2)
    use array
    use global
    implicit none
    integer::l,k,a,b
    doubleprecision::fermi_fn,temp2,n_a_up,n_b_up,n_c_up,n_a_dn,n_b_dn,n_c_dn

    n_a_up=0.0d0
    n_b_up=0.0d0
    n_c_up=0.0d0
    n_a_dn=0.0d0
    n_b_dn=0.0d0
    n_c_dn=0.0d0

    do l=1,nos
        if(tag(l).eq.1)then
            a=2*l-1
            do k=1,2*nos
                fermi_fn=(1/(1.0d0+(exp((evl_s(k)-mu)/temp2))))         
                b=k
                n_a_up=n_a_up+(h(a,b)*conjg(h(a,b)))*fermi_fn
                n_a_dn=n_a_dn+(h(a+1,b)*conjg(h(a+1,b)))*fermi_fn
            enddo
        endif
          
        if((tag(l).eq.2).or.(tag(l).eq.3))then
            a=2*l-1
            do k=1,2*nos
                fermi_fn=(1/(1.0d0+(exp((evl_s(k)-mu)/temp2))))
                b=k
                n_b_up=n_b_up+(h(a,b)*conjg(h(a,b)))*fermi_fn
                n_b_dn=n_b_dn+(h(a+1,b)*conjg(h(a+1,b)))*fermi_fn
            enddo
        endif

        if(tag(l).eq.4)then
            a=2*l-1
            do k=1,2*nos
                fermi_fn=(1/(1.0d0+(exp((evl_s(k)-mu)/temp2))))
                b=k
                n_c_up=n_c_up+(h(a,b)*conjg(h(a,b)))*fermi_fn
                n_c_dn=n_c_dn+(h(a+1,b)*conjg(h(a+1,b)))*fermi_fn
            enddo
        endif
    enddo
    write(800,*)(n_a_up+n_a_dn)/unit_cells,(n_b_up+n_b_dn)/unit_cells,(n_c_up+n_c_dn)/unit_cells
endsubroutine occupation

