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

#ifndef batchkernels_h
#define batchkernels_h

#include "oofemenv.h"
#include "internalstatetype.h"
#include "matresponsemode.h"

#include <string>
#include <vector>

namespace oofem {
class Element;
class Material;
class GaussPoint;
class TimeStep;
class Domain;
class FloatMatrix;

/**
 * @file
 * Interfaces of the batched element path: the element side (ElementKernel) and the material side (MaterialKernel)
 * of a group of identical elements, combined into an ElementBatch by the BatchManager.
 *
 * Each kernel is written once and reports what it produces or needs (the gradient measure and its size, the state
 * variables with their sizes); the BatchManager combines an element kernel with a material kernel when the measures
 * match. A batch evaluates its elements one at a time, passing flat arrays between the kernels:
 *
 *   element kernel: geometry (per element) -> gradients at the IPs (e.g. strains)
 *   material kernel: gradients + state -> stresses (+ new state), stiffness at the IPs
 *   element kernel: stresses -> element forces, stiffness at the IPs -> element stiffness
 *
 * so that a new material works with all element kernels of its gradient measure without code for the combination.
 * Elements or materials a kernel does not accept stay on the object oriented path.
 */

/// Gradient measure produced by an element kernel and accepted by a material kernel.
enum class GradientMeasure {
    SmallStrain3d, ///< Small strain in Voigt notation (xx, yy, zz, yz, xz, xy), 6 components; stress of the same layout.
};

/// Number of components of a gradient measure (and of the corresponding stress).
inline int giveGradientSize(GradientMeasure m)
{
    switch ( m ) {
    case GradientMeasure::SmallStrain3d: return 6;
    }
    return 0;
}


/// A variable of the integration point state of a material kernel (its place in the temp state array of an IP).
struct BatchVariable {
    std::string name;
    InternalStateType type; ///< Corresponding internal state type (IST_Undefined if none).
    int size;               ///< Number of components.
    int offset;             ///< Position in the temp state of an IP.
};


/**
 * Element side of a batch: the kinematics of one element type with its integration rule. One object per batch; it
 * keeps the data of the batch elements it needs (e.g. node coordinates).
 */
class OOFEM_EXPORT ElementKernel
{
public:
    virtual ~ElementKernel() { }

    /// Name for messages.
    virtual const char *giveName() const = 0;
    /// Gradient measure produced at the integration points.
    virtual GradientMeasure giveGradientMeasure() const = 0;
    /// Number of integration points per element.
    virtual int giveNumberOfIPs() const = 0;
    /// Number of element dofs (size of the element vectors and matrices).
    virtual int giveNumberOfDofs() const = 0;
    /// Number of values of the geometry data of an element (see computeGeometry).
    virtual int giveGeometrySize() const = 0;

    /**
     * Whether the kernel computes exactly what the element computes on the object oriented path (its forces and
     * stiffness), for the gradient measure of the kernel.
     * @param reason Reason of a refusal (for the summary of the batches).
     */
    virtual bool accepts(Element &e, std::string &reason) const = 0;
    /// Takes the elements of the batch (all accepted), in the order used by the element index e below.
    virtual void initialize(const std::vector< Element * > &elements) = 0;

    /// Geometry data of element e (e.g. shape function derivatives and integration weights at the IPs).
    virtual void computeGeometry(int e, double *geo) const = 0;
    /// Gradients at the IPs (nip x gradient size) from the element unknowns.
    virtual void computeGradients(const double *geo, const double *ue, double *grad) const = 0;
    /// Element forces (internal forces vector) from the stresses at the IPs (nip x stress size).
    virtual void computeForces(const double *geo, const double *stress, double *fe) const = 0;
    /**
     * Element stiffness from the material stiffness at the IPs (nip x stress size x gradient size, row major).
     * @param symmetric The material stiffness matrices are symmetric (then the element stiffness is).
     */
    virtual void computeStiffness(const double *geo, const double *D, bool symmetric, FloatMatrix &Ke) const = 0;
};


/**
 * Material side of a batch: the constitutive update of one material at arrays of integration points. One object per
 * batch, initialized from the material of its elements.
 *
 * The state of an IP is kept in two arrays: the committed state (of the last converged step, giveCommittedStateSize
 * values) and the temp state (of the current iteration, giveTempStateSize values, including the variables reported
 * by giveVariables). While the object oriented statuses exist, they hold the committed state: pullFromStatus reads
 * it, pushToStatus writes the temp state into the temp values of the status, which the status then commits.
 */
class OOFEM_EXPORT MaterialKernel
{
public:
    virtual ~MaterialKernel() { }

    /// Name for messages.
    virtual const char *giveName() const = 0;
    /// Gradient measure accepted.
    virtual GradientMeasure giveGradientMeasure() const = 0;
    /// Number of values of the committed state of an IP.
    virtual int giveCommittedStateSize() const { return 0; }
    /// Number of values of the temp state of an IP.
    virtual int giveTempStateSize() const = 0;
    /// Variables of the temp state.
    virtual const std::vector< BatchVariable > &giveVariables() const = 0;

    /**
     * Whether the kernel computes exactly what the material computes for the integration points of element e.
     * @param reason Reason of a refusal.
     */
    virtual bool accepts(Element &e, std::string &reason) const = 0;
    /**
     * Whether the kernel can be used in this evaluation (checked before each assembly; e.g. no field has been
     * registered since the batch was built that the kernel does not take into account).
     */
    virtual bool isApplicable(TimeStep * /*tStep*/) const { return true; }
    /// Takes the material of the batch elements.
    virtual void initialize(Material *mat) = 0;

    /**
     * Constitutive update at nip integration points: the stresses and the temp state from the gradients and the
     * committed state.
     * @param stateC Committed state (nip x committed size), nullptr if the size is 0.
     * @param stateT Temp state (nip x temp size), written.
     * @param stress Stresses (nip x stress size), written.
     */
    virtual void integrate(int nip, const double *grad, const double *stateC, double *stateT, double *stress,
                           TimeStep *tStep) const = 0;
    /**
     * Material stiffness at nip integration points (nip x stress size x gradient size, row major), for the temp state.
     * @return Whether the matrices are symmetric.
     */
    virtual bool computeStiffness(int nip, const double *stateC, const double *stateT, double *D, MatResponseMode rmode,
                                  TimeStep *tStep) const = 0;

    /// Reads the committed state of an IP from its status.
    virtual void pullFromStatus(GaussPoint * /*gp*/, double * /*stateC*/) const { }
    /**
     * Sets the temp state of an IP from its committed state (as initTempStatus does in a status), after the committed
     * state was read from the statuses (at the creation of the batch, after a restart): the tangent may be assembled
     * before the first constitutive update of a step and reads the temp state. The default does nothing (for kernels
     * without committed state).
     */
    virtual void initTempState(const double * /*stateC*/, double * /*stateT*/) const { }
    /// Writes the temp state of an IP into its status.
    virtual void pushToStatus(GaussPoint *gp, const double *stateT) const = 0;
    /// The committed state that results from committing the temp state of an IP (the default: nothing to keep).
    virtual void commit(const double * /*stateT*/, double * /*stateC*/) const { }
};
} // end namespace oofem
#endif // batchkernels_h
