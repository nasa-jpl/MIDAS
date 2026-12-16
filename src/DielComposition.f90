SUBROUTINE DielComposition(m_lambdas,Cells)
    
    USE Initialization
    USE common_variables
    USE iso_fortran_env
        
    Implicit NONE
    
    ! IN/OUT 
    COMPLEX(kind=8), Dimension(Ndiel,Nfreq), INTENT(IN) :: m_lambdas
    type (Cell), Dimension(Nbc), INTENT(INOUT):: Cells
    
    ! local 
    Integer :: ii,ii_diel
    real(kind=8) :: mrp,mip,rp,ip
       
    
    !! It is in this subroutine the dielectric constant is selected for each cell ! Cell.m_cell and Cell.Eps_cell
    !! later in UpdateCellsParameters, depending on the dielectric properties decided here and on the wavelength 
    !! in consideration, lambda_s per cell will be determined ! Then, if required by the user, Sc for each cell can be adapted to its lambda_s
    
    !! ATTENTION : Cells(ii)%num_diel is set here as it is used just after to retrieve the good m value for each cell from m_lambdas
    ! cell%num_diel (in case if was not already initialized in Write_geometry_files.f90)
    ! if 'fromshapefile' : num_diel is read from shapefile and if 'random2' num_diel is initialized in get_diel_values_lambdas (below)
    If (trim(dielcomp_option) == 'fromonlymfile') then 
        Cells(1:Nbc)%n_diel = 1;
    ElseIf ((trim(dielcomp_option) == 'fromdielcompositionfile') .OR. (trim(dielcomp_option) == 'random1')) then
        if ((trim(dielcomp_option) == 'fromdielcompositionfile') .AND. (Ndiel .lt. Nbc)) then
            if (rank .eq. 0) then
                Write(*,'(a,i0,a,i0,a)') 'ERROR in DielComposition: dielcomposition.dat has only ', Ndiel, &
                    ' rows but there are ', Nbc, ' cells to map - cannot assign a dielectric value to every cell.'
            endif
            stop 1
        endif
        Cells(1:Nbc)%n_diel = (/1:Nbc/); ! for the other option ('fromshapefile') is read from shape file !
    endif
    
    !! Since Cell.m_cell and Cell.Eps_cell can vary with the frequency this subroutine should be called inside the loop on lambda!
    if ((trim(dielcomp_option) == 'fromshapefile') .OR. (trim(dielcomp_option) == 'fromdielcompositionfile') &
        .OR. (trim(dielcomp_option) == 'fromdieltable') .OR. (trim(dielcomp_option) == 'fromonlymfile')) then
        Do ii= 1,Nbc
            ii_diel = Cells(ii)%n_diel;
            Cells(ii)%m_n = m_lambdas(ii_diel,num_freq);
            
            mrp = real(m_lambdas(ii_diel,num_freq))
            mip = imag(m_lambdas(ii_diel,num_freq)) ; 
            rp = mrp**2-mip**2;
            ip = 2*mrp*mip;
            Cells(ii)%Eps_n = rp+J*ip  
            Cells(ii)%lambda_n = Lambda_w/sqrt(rp)
            ! Update scatterer Dlam
            Cells(ii)%Dlamb_n = Cells(ii)%lambda_n/Cells(ii)%Sc;
        EndDo        
    else ! I think it will be the same as fromshapefile and fromdielcompositionfile as we will use also Cells(ii)%num_diel and m_lambdas properly generated for
        ! the two random options in get_diel_values_lambdas
        if (rank .eq. 0) then
            Write(*,*) 'This dielcomp_option is still under development ! Thank you for your patience!';
        endif
        stop 0
    EndIf     
END SUBROUTINE DielComposition
    
SUBROUTINE get_diel_values_lambdas(m_file_name,Wavesle,m_lambdas)

    USE Initialization
    USE common_variables
    USE iso_fortran_env
    USE strings
    USE DiverseUtil

    Implicit NONE

    ! IN/OUT
    character(250), dimension(Ndiel), INTENT(IN) :: m_file_name
    Real(kind=8), Dimension(Nfreq), INTENT(IN) :: Wavesle   ! simulation wavelengths, in m/mm/um (see lamb_mag)
    COMPLEX(kind=8), Dimension(:,:), allocatable, INTENT(OUT) :: m_lambdas
    
    ! out : m_lambdas - Ndiel x Nfreq  ==> Ndiel is the number of mfiles for 'fromshapefile' OR 'fromonlymfile' OR 'random2'
    !                                      Ndiel is 2 (min & max values) for 'random1'
    !                                      Ndiel = Nbfilelines for 'fromdielcompositionfile'. Since we don't have any information yet about Nbc
                                                                  ! we will read all the available m values and compare later with Nbc.  
        
    ! local 
    Integer :: ii,jj,nn,dd,nvals,ios,kk, nitems,n,nargs,Nfreq_dielfile, n_columns
    Real(kind=8) :: lmbd, mrp, mip,eps_r, eps_i, abs_eps, f_sim
    character(250) :: fname;
    Complex(kind=8), Dimension(:), allocatable :: ms_mfile
    Real(kind=8), Dimension(:), allocatable :: lam_mfile
    Real(kind=8), Dimension(:), allocatable :: lamb_ii
    Character(200) cc,frmt
    character(100),dimension(3) :: args1
    character(100),dimension(2) :: args2
    character(len=256) :: line
    character :: type_diel
    character(len=32), dimension(:), allocatable :: diel_freqs
        
    if (trim(dielcomp_option) == 'fromdielcompositionfile') then
        !Allocate(m_lambdas(Ndiel,Nfreq));
        !m_lambdas = 1.; ! Actually m_lambdas is useless for this option at this level as we will not need any information about m or lambda inside the scatterer
                        ! before having all the discretization info from the shape file. so we simply allocate 1x Nfreq and initialize it to 1 just to be 
                        ! consistent with regard to the other options
        
        Open(11,File = trim('inputs/dielcomposition.dat'))
        read(11,'(a)'),cc; read(11,'(a)'),cc;
        call parse(cc,'=',args1,nargs);
        read(args1(3),'(i)'), Nfreq_dielfile
        call parse(args1(2),';',args2,nargs);
        read(args2(1),'(i)'), Ndiel
        
        Allocate(m_lambdas(Ndiel,Nfreq));
        Allocate(lamb_ii(2*Nfreq_dielfile))
        read(11,*),cc
        if (Nfreq .le. Nfreq_dielfile) then 
            frmt = '(i8,';
            Do ii=1, Nfreq_dielfile-1
                frmt = trim(frmt)//'f9.4,f9.4,'
            EndDo 
            frmt = trim(frmt)//'f9.4,f9.4)';
                        
            Do ii= 1,Ndiel
                read(11,trim(frmt)) dd,lamb_ii(:)
                do jj = 1,Nfreq
                    m_lambdas(ii,jj) = lamb_ii(2*jj-1)+J*lamb_ii(2*jj);                    
                EndDo                
            EndDo 
            close(11)  
        elseif (Nfreq_dielfile .eq. 1) then ! we use this single value for all calculated frequencies 
            Do ii= 1,Ndiel
                read(11,'(i8,f9.4,f9.4)') jj,mrp,mip
                m_lambdas(ii,:) = mrp+J*mip;                                   
            EndDo
            close(11)
        else ! too complicated to decide here -> error 
            if (rank .eq. 0) then
                Write(*,'(a,a)') 'Nfreq_dielfile < Nfreq and .ne. to 1 ! Please use another dielcompositionfile !! '     
            endif
            stop 1
        endif

    elseif (trim(dielcomp_option) == 'fromdieltable') then 
        !! the dielectric table has Ndiel rows, and Nfreqs columns, to read and store into m_lambdas
        Allocate(m_lambdas(Ndiel,Nfreq))
        fname = m_file_name(1);
        Open(11,File = trim(fname)) 
        read(11,'(a)') line   ! whole header line
        if ((INDEX(line, 'eps') .gt. 0) .or. (INDEX(line, 'EPS') .gt. 0)) then   ! the word eps, not any of the letters e/p/s
            type_diel = 'e'
        else
            type_diel = 'm'
        endif
        ! read separately the first dielectric to make sure we have the correct number of frequencies 
        read(11,'(a)') line
        call split_line(line, diel_freqs, n_columns)
        if (n_columns .lt. 2*Nfreq+1) then ! update with .lt. instead of .eq. to be flexible and alllow for extra columns for vf_i vf_l vf_a
            if (rank .eq. 0) then
                Write(*,'(a,a,a)') 'Error while reading m values from ',fname,': the number of columns does not correspond to the number of frequencies!'
            endif
            stop 1
        endif 
        Do nn = 1,Nfreq
            read (diel_freqs(2*nn),'(f9.6)'),mrp
            read (diel_freqs(2*nn+1),'(f9.6)'),mip
            m_lambdas(1,nn) = mrp + J* mip
        enddo
        Do ii= 2,Ndiel
            read(11,'(a)') line
            call split_line(line, diel_freqs, n_columns)
            Do nn = 1,Nfreq
                read (diel_freqs(2*nn),'(f9.6)'),mrp
                read (diel_freqs(2*nn+1),'(f9.6)'),mip
                m_lambdas(ii,nn) = mrp + J* mip 
            enddo
        EndDo   
        
        ! convert eps to m if needed 
        if (type_diel == 'e') then 
            Do ii= 1,Ndiel
                Do nn = 1,Nfreq
                    eps_r = real(m_lambdas(ii,nn))
                    eps_i = imag(m_lambdas(ii,nn))
                    abs_eps = sqrt(eps_r**2+eps_i**2)
                    mrp = sqrt((abs_eps+eps_r)/2.)
                    mip = sqrt((abs_eps-eps_r)/2.)
                    m_lambdas(ii,nn) = mrp + J* mip 
                enddo
            EndDo   
        endif
        
    else 
        !! Ndiel >=1 if (trim(dielcomp_option) == 'fromshapefile') .OR. (trim(dielcomp_option) == 'random2') : we read from Ndiel different m files 
        !! Ndiel = 2 if (trim(dielcomp_option) == 'random1') : we read m min and max values from m files, they can or not depend on frequency 
        !! Ndiel = 1 if (trim(dielcomp_option) == 'fromonlymfile') : ! we read m per frequency from the only available m file
        Allocate(m_lambdas(Ndiel,Nfreq));
        ! we read m values from m files, they can or not depend on frequency.
        ! An m file can have any number of rows (Wavelength(um) Re(n) Im(n) ...): for each simulation frequency
        ! we take the row with the closest frequency (from its wavelength column, in um). A file with a single row
        ! is used for all the frequencies (its wavelength is then not used).
        Do dd=1,Ndiel
            fname = m_file_name(dd);
            Open(11,File = trim(fname), status='old', action='read', iostat=ios)
            if (ios .ne. 0) then
                if (rank .eq. 0) Write(*,'(a,a)') 'Error: cannot open m-file ',trim(fname)
                stop 1
            endif

            ! 1st pass: count the data rows
            Do ii=1,3; read (11,*); enddo !3 first info lines in an m file
            nvals = 0;
            Do
                read (11,*,iostat=ios) lmbd,mrp,mip
                if (ios .lt. 0) exit   ! end of file
                if (ios .gt. 0) then
                    if (rank .eq. 0) Write(*,'(a,i0,a,a)') 'Error: cannot read data row ',nvals+1,' of m-file ',trim(fname)
                    stop 1
                endif
                nvals = nvals + 1;
            Enddo
            if (nvals .eq. 0) then
                if (rank .eq. 0) Write(*,'(a,a)') 'Error: no data row in m-file ',trim(fname)
                stop 1
            endif

            ! 2nd pass: store the wavelengths (um) and the m values
            Allocate(lam_mfile(nvals), ms_mfile(nvals))
            rewind(11)
            Do ii=1,3; read (11,*); enddo
            Do ii=1,nvals
                read (11,*) lam_mfile(ii),mrp,mip
                ms_mfile(ii) = mrp+J*mip
            Enddo
            close(11);
            if ((nvals .gt. 1) .and. any(lam_mfile .le. 0.d0)) then
                if (rank .eq. 0) Write(*,'(a,a)') 'Error: wavelengths (um) must be > 0 in m-file ',trim(fname)
                stop 1
            endif

            ! for each simulation frequency, take the m-file row with the closest frequency
            Do nn=1,Nfreq
                if (nvals .eq. 1) then
                    kk = 1
                else
                    f_sim = 1.d0/(Wavesle(nn)/10.d0**lamb_mag)          ! frequency/C0, in 1/m
                    kk = minloc(abs(1.d6/lam_mfile - f_sim), 1)         ! lam_mfile in um -> 1.d6/lam_mfile in 1/m
                    if ((rank .eq. 0) .and. (abs(1.d6/lam_mfile(kk) - f_sim) .gt. 0.05d0*f_sim)) then
                        Write(*,'(a,a,a,es12.5,a,es12.5,a)') 'WARNING: ',trim(fname),': closest m-file wavelength ', &
                            lam_mfile(kk),' um is > 5% (in frequency) from the simulation wavelength ',1.d6/f_sim,' um'
                    endif
                endif
                m_lambdas(dd,nn) = ms_mfile(kk)
            EndDo
            Deallocate(lam_mfile, ms_mfile)
        endDo
    endif
ENDSUBROUTINE get_diel_values_lambdas
    
integer function nitems(line)
    
    ! number of space-separated items in a line
    ! function nitems from https://www.tek-tips.com/viewthread.cfm?qid=1688013

    character line*(*)    
    logical back
    integer length
    
    back = .true.        
    length = len_trim(line)    
    k = index(line(1:length), ' ', back)
    if (k == 0) then
        nitems = 0
        return
    end if    
    
    nitems = 1
    do 
        ! starting with the right most blank space, 
        ! look for the next non-space character down
        ! indicating there is another item in the line
        do
            if (k <= 0) exit
            
            if (line(k:k) == ' ') then
                k = k - 1
                cycle
            else
                nitems = nitems + 1
                exit
            end if
            
        end do
        
        ! once a non-space character is found,
        ! skip all adjacent non-space character
        do
            if ( k<=0 ) exit
            
            if (line(k:k) /= ' ') then
                k = k - 1
                cycle
            end if
            
            exit
            
        end do
        
        if (k <= 0) exit
            
    end do
end function nitems     
 
