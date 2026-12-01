MODULE TwoMoment_CollisionLinearAlgebraModule_OrderV
  ! Final compatibility linear residual check, sec:acceptanceexact.
  ! No Newton solver, derivative construction, matrix scaling or rescue.
  USE KindModule, ONLY: DP
  USE LinearAlgebraModule, ONLY: VectorNorm2
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: CheckLinearStep
CONTAINS
  SUBROUTINE CheckLinearStep &
    (Matrix,RightHandSide,Step,Defect,ReferencePower,DefectRatio,DescentProduct,Error,MatrixAction_Option)
    ! Full computed  action: ||Matrix*Step-RightHandSide|| / ||RightHandSide||
    ! and descent against -RightHandSide. No arithmetic-error enclosure or
    ! mantissa/exponent reconstruction. Matrix/Step are the original full
    ! system, including variables recovered after local elimination.
    REAL(DP),INTENT(in)::Matrix(:,:),RightHandSide(:),Step(:)
    REAL(DP),INTENT(out)::Defect(:),DefectRatio,DescentProduct
    ! Optional original matrix action, before subtracting RightHandSide.
    REAL(DP),INTENT(out),OPTIONAL :: MatrixAction_Option(:)
    INTEGER,INTENT(out)::ReferencePower,Error
    REAL(DP)::BaseNorm,DefectNorm
    INTEGER::nRows,nColumns
    Error=1
    ReferencePower=0
    nRows=SIZE(Matrix,1)
    nColumns=SIZE(Matrix,2)
    IF(nRows<1.OR.nColumns<1.OR.SIZE(RightHandSide)/=nRows.OR.SIZE(Step)/=nColumns &
      .OR.SIZE(Defect)/=nRows)RETURN
    Defect=MATMUL(Matrix,Step)
    IF(PRESENT(MatrixAction_Option))THEN
      IF(SIZE(MatrixAction_Option)/=nRows)RETURN
      MatrixAction_Option=Defect
    END IF
    Defect=Defect-RightHandSide
    Error=4
    CALL VectorNorm2(nRows,RightHandSide,1,BaseNorm)
    CALL VectorNorm2(nRows,Defect,1,DefectNorm)
    IF(.NOT.(BaseNorm>0.0_DP))RETURN
    DefectRatio=DefectNorm/BaseNorm
    ! Positive norm division preserves the descent sign and avoids squaring
    ! tiny residual units. DescentProduct is this dimensionless dot product.
    DescentProduct=-DOT_PRODUCT(RightHandSide/BaseNorm,Defect/BaseNorm+RightHandSide/BaseNorm)
    ! One eighth is the design's unchanged full linear-defect requirement.
    IF(.NOT.(DefectRatio<=0.125_DP.AND.DescentProduct<0.0_DP))RETURN
    Error=0
  END SUBROUTINE CheckLinearStep

END MODULE TwoMoment_CollisionLinearAlgebraModule_OrderV
