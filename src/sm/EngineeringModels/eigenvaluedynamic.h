/*
 *
 *                 #####    #####   ######  ######  ###   ###
 *               ##   ##  ##   ##  ##      ##      ## ### ##
 *              ##   ##  ##   ##  ####    ####    ##  #  ##
 *             ##   ##  ##   ##  ##      ##      ##     ##
 *            ##   ##  ##   ##  ##      ##      ##     ##
 *            #####    #####   ##      ######  ##     ##
 *
 *
 *             OOFEM : Object Oriented Finite Element Code
 *
 *               Copyright (C) 1993 - 2025   Borek Patzak
 *
 *
 *
 *       Czech Technical University, Faculty of Civil Engineering,
 *   Department of Structural Mechanics, 166 29 Prague, Czech Republic
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#ifndef eigenvaluedynamic_h
#define eigenvaluedynamic_h

#include "engngm.h"
#include "sparsegeneigenvalsystemnm.h"
#include "sparsemtrx.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "geneigvalsolvertype.h"
#include "eigenvectorprimaryfield.h"

///@name Input fields for EigenValueDynamic
//@{
#define _IFT_EigenValueDynamic_Name "eigenvaluedynamic"
#define _IFT_EigenValueDynamic_nroot "nroot"
#define _IFT_EigenValueDynamic_rtolv "rtolv"
#define _IFT_EigenValueDynamic_stype "stype"
#define _IFT_EigenValueDynamic_shift "shift"
//@}

namespace oofem {
/**
 * This class implements way for examining eigenvalues and eigenvectors in
 * dynamic problems.
 *
 * Solution of this problem is base on equation in the form of: @f$ K\cdot y=w M\cdot y @f$
 * Currently eigenvalue problem is solved using subspace iteration.
 * Tasks:
 * - Assembling the governing equation in the form @f$ K\cdot y=wM\cdot y@f$.
 * - Creating Numerical method for @f$ K\cdot y=wM\cdot y@f$.
 * - Interfacing Numerical method to Elements.
 */
class EigenValueDynamic : public EngngModel
{
private:
    std :: unique_ptr< EigenVectorPrimaryField > field;
    FloatArray eigVal;
    int activeVector;
    // int restoreFlag;
    SparseMtrxType sparseMtrxType;
    int numberOfRequiredEigenValues;
    /// Relative tolerance.
    double rtolv;
    /// Spectral shift given in input (used when explicitShift is set, otherwise estimated from K and M).
    double shift = 0.;
    bool explicitShift = false;
    std :: unique_ptr< SparseGeneralEigenValueSystemNM > nMethod;
    GenEigvalSolverType solverType;

public:
    EigenValueDynamic(int i, EngngModel *master=nullptr);
    virtual ~EigenValueDynamic() { }

    void solveYourself() override;
    void doStepOutput(TimeStep *tStep) override;
    void printOutputAt(FILE *file, TimeStep *tStep) override;
    void updateYourself(TimeStep *tStep) override;

    int giveUnknownDictHashIndx(ValueModeType mode, TimeStep *tStep) override;
    double giveUnknownComponent(ValueModeType type, TimeStep *tStep, Domain *d, Dof *dof) override;
    bool newDofHandling() override { return true; }
    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;
    void saveContext(DataStream &stream, ContextMode mode) override;
    void restoreContext(DataStream &stream, ContextMode mode) override;
    TimeStep *giveNextStep() override;
    NumericalMethod *giveNumericalMethod(MetaStep *mStep) override;
    /// Makes eigen mode i (1-based) the current step, with the element states of the mode (see updateModeState).
    void setActiveVector(int i) override;

    double giveEigenValue(int eigNum) override { return eigVal.at(eigNum); }

    const char *giveClassName() const override { return "EigenValueDynamic"; }

protected:
    /**
     * Evaluates the element states (strains and stresses of the materials) at the mode shape of the step tStep
     * (its number is the mode, set by the caller) and commits them to the material statuses, so that the element
     * values of the outputs belong to the mode; tStep gets a new solution state counter. Meaningful for materials
     * without history (a material with history carries it from one mode to the next).
     */
    void updateModeState(TimeStep *tStep);
    /// Whether the warning about temperature and eigenstrain loads in the states of the modes was given.
    bool modeStateLoadsWarned = false;
};
} // end namespace oofem
#endif // eigenvaluedynamic_h
