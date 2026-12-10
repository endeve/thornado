MODULE NeutrinoElectronScatteringModule
  USE KindModule, ONLY: DP,Zero,One
  USE NeutrinoOpacitiesComputationModule, ONLY: DiscreteScatteringBalance
  USE UnitsModule, ONLY: MeV,Centimeter,BoltzmannConstant
  USE RadiationFieldsModule, ONLY: nSpecies
  USE EquationOfStateModule_TABLE, ONLY: ComputeElectronChemicalPotential_TABLE
  USE NeutrinoLeptonInteractionsModule, ONLY: EnsureGeneralKernelWorkspace,CheckLeptonKernelLookup
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
#ifdef MICROPHYSICS_WEAKLIB
  USE wlLeptonicTableSourceModule, ONLY: LeptonicTablesReady
  USE wlLeptonicOpacityTableIOModule, ONLY: nLeptonicTableProcesses, iLeptonicTable_NES
  USE wlChargedLeptonScatteringTableModule, ONLY: ElectronScatteringTableReady,InterpolateElectronScatteringTable
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: CalculateAllPhout
#endif
  IMPLICIT NONE
  PRIVATE
  INTEGER :: nE_NES=0,nX_NES=0,nL_NES=2,nCurrents_NES=4
  REAL(DP), ALLOCATABLE :: Energies(:),Thermal(:),MuElectron(:)
  ! Raw Bruenn-normalized coefficients: four independent neutrino/current
  ! combinations, stored in the de-excitation triangle for both moments.
  REAL(DP), ALLOCATABLE :: PhiElectron(:,:,:,:,:)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET(nE_NES,nX_NES,nL_NES,nCurrents_NES,Energies,Thermal,MuElectron,PhiElectron)
#elif defined(THORNADO_OACC)
    !$ACC DECLARE CREATE(nE_NES,nX_NES,nL_NES,nCurrents_NES,Energies,Thermal,MuElectron,PhiElectron)
#endif
  REAL(DP), PARAMETER :: KernelUnit=One/(Centimeter*MeV**3)
  PUBLIC :: InitializeGeneralNES,FinalizeGeneralNES,ComputeGeneralNESKernels
  PUBLIC :: GetGeneralNESKernel,ComputeGeneralNESRates,ComputeGeneralNESFluxRates
CONTAINS
  SUBROUTINE InitializeGeneralNES(E,NPoints,NTheta,FirstMoment_Option)
    REAL(DP), INTENT(IN) :: E(:)
    INTEGER, INTENT(IN) :: NPoints,NTheta
    LOGICAL, INTENT(IN), OPTIONAL :: FirstMoment_Option
#ifdef MICROPHYSICS_WEAKLIB
    LOGICAL :: RequestedTables(nLeptonicTableProcesses)
#endif
    IF(ALLOCATED(Energies))CALL FinalizeGeneralNES
    nE_NES=SIZE(E);nX_NES=NPoints;nCurrents_NES=MIN(nSpecies,4)
    nL_NES=2
    IF(PRESENT(FirstMoment_Option))nL_NES=MERGE(2,1,FirstMoment_Option)
    ALLOCATE(Energies(nE_NES),Thermal(nX_NES),MuElectron(nX_NES),PhiElectron(nE_NES,nE_NES,nCurrents_NES,nX_NES,nL_NES))
    Energies=E;Thermal=Zero;MuElectron=Zero;PhiElectron=Zero
    ! Only NES is requested by this owner; other direct processes initialize
    ! through InitializeNeutrinoLeptonInteractions with their own selection.
#ifdef MICROPHYSICS_WEAKLIB
    RequestedTables = .FALSE.
    RequestedTables(iLeptonicTable_NES) = .TRUE.
    CALL EnsureGeneralKernelWorkspace(E,NTheta,RequestedTables)
#endif
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA MAP(to:Energies,Thermal,MuElectron,PhiElectron)
    !$OMP TARGET UPDATE TO(nE_NES,nX_NES,nL_NES,nCurrents_NES)
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE(Energies,Thermal,MuElectron,PhiElectron,nE_NES,nX_NES,nL_NES,nCurrents_NES)
#endif
  END SUBROUTINE InitializeGeneralNES

  SUBROUTINE FinalizeGeneralNES
    IF(.NOT.ALLOCATED(Energies))RETURN
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP(delete:Energies,Thermal,MuElectron,PhiElectron)
#endif
    DEALLOCATE(Energies,Thermal,MuElectron,PhiElectron);nE_NES=0;nX_NES=0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO(nE_NES,nX_NES)
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE(nE_NES,nX_NES)
#endif
  END SUBROUTINE FinalizeGeneralNES

  SUBROUTINE ComputeGeneralNESKernels(D,T,Ye,Ym,Active,NPoints,Indices)
    REAL(DP), INTENT(IN) :: D(:),T(:),Ye(:),Ym(:)
    LOGICAL, INTENT(IN) :: Active(:)
    INTEGER, INTENT(IN) :: NPoints
    INTEGER, INTENT(IN), OPTIONAL :: Indices(:)
    INTEGER(INT64) :: LookupError
    REAL(DP) :: Mu,P(34,2),E1,E3
    LOGICAL :: Wanted(34)
    INTEGER :: A,X,I,J,S,L
    LookupError=0_INT64
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE(X,Mu)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE(X,Mu)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO PRIVATE(X,Mu)
#endif
    DO A=1,NPoints
      X=A
      IF(PRESENT(Indices))X=Indices(A)
      Thermal(X)=BoltzmannConstant*T(X)/MeV
      MuElectron(X)=Zero
      IF(Active(X))THEN
        CALL ComputeElectronChemicalPotential_TABLE(D(X),T(X),Ye(X),Ym(X),Mu)
        MuElectron(X)=Mu/MeV
      END IF
    END DO
#ifdef MICROPHYSICS_WEAKLIB
    IF(ElectronScatteringTableReady)THEN
      CALL InterpolateElectronScatteringTable(Thermal,MuElectron,Active,NPoints,Indices,PhiElectron,LookupError)
      CALL CheckLeptonKernelLookup(LookupError,nE_NES,D,T,Ye,Ym)
      RETURN
    END IF
#endif
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) PRIVATE(X,S,L,P,Wanted,E1,E3) MAP(tofrom:LookupError)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE(X,S,L,P,Wanted,E1,E3) COPY(LookupError)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) PRIVATE(X,S,L,P,Wanted,E1,E3)
#endif
    DO A=1,NPoints
    DO J=1,nE_NES
    DO I=1,nE_NES
      X=A
      IF(PRESENT(Indices))X=Indices(A)
      IF(I>J)CYCLE
      PhiElectron(I,J,:,X,:)=Zero
      IF(.NOT.Active(X))CYCLE
      E1=Energies(J)/MeV;E3=Energies(I)/MeV
      Wanted=.FALSE.;Wanted(1:2*nCurrents_NES)=.TRUE.
#ifdef MICROPHYSICS_WEAKLIB
      CALL CalculateAllPhout(J,I,E1,E3,Thermal(X),MuElectron(X),Zero,P(:,1:nL_NES),nL_NES,Wanted)
#else
      P=Zero
#endif
      IF(ANY(P(:,1)<Zero))THEN
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OMP)
    !$OMP ATOMIC WRITE
#elif defined(THORNADO_OACC)
    !$ACC ATOMIC WRITE
#endif
        LookupError=(INT(X-1,INT64)*nE_NES+J-1)*nE_NES+I
        CYCLE
      END IF
      DO L=1,nL_NES
      DO S=1,nCurrents_NES
        PhiElectron(I,J,S,X,L)=P(2*S-1,L)+P(2*S,L)
      END DO
      END DO
    END DO
    END DO
    END DO
    CALL CheckLeptonKernelLookup(LookupError,nE_NES,D,T,Ye,Ym)
  END SUBROUTINE ComputeGeneralNESKernels

  REAL(DP) FUNCTION GetGeneralNESKernel(S,R,Q,X,Moment)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(IN) :: S,R,Q,X,Moment
    INTEGER :: FamilySpecies
    FamilySpecies=S
    IF(S>4)FamilySpecies=S-2
    GetGeneralNESKernel=PhiElectron(MIN(R,Q),MAX(R,Q),FamilySpecies,X,Moment)
  END FUNCTION GetGeneralNESKernel

  SUBROUTINE ComputeGeneralNESRates(T,W2,Dnu,F0,Active,NPoints,Indices,Eta,Chi,R)
    REAL(DP), INTENT(IN) :: T(:),W2(:),Dnu(:,:,:),F0(:,:,:)
    LOGICAL, INTENT(IN) :: Active(:)
    INTEGER, INTENT(IN) :: NPoints
    INTEGER, INTENT(IN), OPTIONAL :: Indices(:)
    REAL(DP), INTENT(INOUT) :: Eta(:,:,:),Chi(:,:,:),R(:,:,:)
    REAL(DP) :: SumIn,SumOut,SumR,InKernel,OutKernel,DB,F
    INTEGER :: A,X,S,I,J
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE(X,I,SumIn,SumOut,SumR,InKernel,OutKernel,DB,F)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE(X,I,SumIn,SumOut,SumR,InKernel,OutKernel,DB,F)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) PRIVATE(X,I,SumIn,SumOut,SumR,InKernel,OutKernel,DB,F)
#endif
    DO A=1,NPoints
    DO S=1,nSpecies
    DO J=1,nE_NES
      X=A
      IF(PRESENT(Indices))X=Indices(A)
      SumIn=Zero;SumOut=Zero;SumR=Zero
      IF(Active(X))THEN
        DO I=1,nE_NES
          F=GetGeneralNESKernel(S,I,J,X,1)*KernelUnit
          DB=DiscreteScatteringBalance(F0(MIN(I,J),S,X),F0(MAX(I,J),S,X), &
            MIN(Energies(I),Energies(J)),MAX(Energies(I),Energies(J)),T(X))
          IF(I<=J)THEN
            OutKernel=F;InKernel=F*DB
          ELSE
            InKernel=F;OutKernel=F*DB
          END IF
          SumIn=SumIn+W2(I)*InKernel*Dnu(I,S,X)
          SumOut=SumOut+W2(I)*OutKernel*(One-Dnu(I,S,X))
          SumR=SumR+W2(I)*(InKernel*Dnu(I,S,X)*(One-Dnu(J,S,X)) &
            -OutKernel*Dnu(J,S,X)*(One-Dnu(I,S,X)))
        END DO
      END IF
      Eta(J,S,X)=SumIn;Chi(J,S,X)=SumIn+SumOut;R(J,S,X)=SumR
    END DO
    END DO
    END DO
  END SUBROUTINE ComputeGeneralNESRates

  SUBROUTINE ComputeGeneralNESFluxRates(T,W2,F0,I1,I2,I3,Active,NPoints,Indices,LIn1,LIn2,LIn3,LOut1,LOut2,LOut3)
    REAL(DP), INTENT(IN) :: T(:),W2(:),F0(:,:,:),I1(:,:,:),I2(:,:,:),I3(:,:,:)
    LOGICAL, INTENT(IN) :: Active(:)
    INTEGER, INTENT(IN) :: NPoints
    INTEGER, INTENT(IN), OPTIONAL :: Indices(:)
    REAL(DP), INTENT(INOUT) :: LIn1(:,:,:),LIn2(:,:,:),LIn3(:,:,:),LOut1(:,:,:),LOut2(:,:,:),LOut3(:,:,:)
    REAL(DP) :: SumIn(3),SumOut(3),InKernel,OutKernel,DB,F,Flux(3)
    INTEGER :: A,X,S,I,J
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE(X,I,SumIn,SumOut,InKernel,OutKernel,DB,F,Flux)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE(X,I,SumIn,SumOut,InKernel,OutKernel,DB,F,Flux)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) PRIVATE(X,I,SumIn,SumOut,InKernel,OutKernel,DB,F,Flux)
#endif
    DO A=1,NPoints
    DO S=1,nSpecies
    DO J=1,nE_NES
      X=A
      IF(PRESENT(Indices))X=Indices(A)
      SumIn=Zero;SumOut=Zero
      IF(Active(X))THEN
        DO I=1,nE_NES
          F=GetGeneralNESKernel(S,I,J,X,2)*KernelUnit
          DB=DiscreteScatteringBalance(F0(MIN(I,J),S,X),F0(MAX(I,J),S,X), &
            MIN(Energies(I),Energies(J)),MAX(Energies(I),Energies(J)),T(X))
          IF(I<=J)THEN
            OutKernel=F;InKernel=F*DB
          ELSE
            InKernel=F;OutKernel=F*DB
          END IF
          Flux=[I1(I,S,X),I2(I,S,X),I3(I,S,X)]
          SumIn=SumIn+W2(I)*InKernel*Flux
          SumOut=SumOut+W2(I)*OutKernel*Flux
        END DO
      END IF
      LIn1(J,S,X)=SumIn(1);LIn2(J,S,X)=SumIn(2);LIn3(J,S,X)=SumIn(3)
      LOut1(J,S,X)=SumOut(1);LOut2(J,S,X)=SumOut(2);LOut3(J,S,X)=SumOut(3)
    END DO
    END DO
    END DO
  END SUBROUTINE ComputeGeneralNESFluxRates
END MODULE NeutrinoElectronScatteringModule
