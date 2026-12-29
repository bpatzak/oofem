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
#include "materialmode.h"
#include "matresponsemode.h"
#include "valuemodetype.h"
#include "batch/batchoperation.h"
#include "error.h"

#include <atomic>
#include <string>
#include <vector>

namespace oofem {
class Element;
class Material;
class GaussPoint;
class TimeStep;
class Domain;

/**
 * @file
 * Interfaces of the batched element path: the element side (ElementKernel) and the material side (MaterialKernel)
 * of a group of identical elements, combined into an ElementBatch by the BatchManager.
 *
 * Each kernel is written once and reports what it produces or needs (the gradient measure and its size, the state
 * variables with their sizes); the BatchManager combines an element kernel with a material kernel when the measures
 * match. A batch evaluates its elements in groups (see BatchLanes), passing flat arrays between the kernels:
 *
 *   element kernel: geometry (per element) -> gradients at the IPs (e.g. strains)
 *   material kernel: gradients + state -> stresses (+ new state), stiffness at the IPs
 *   element kernel: stresses -> element forces, stiffness at the IPs -> element stiffness
 *
 * so that a new material works with all element kernels of its gradient measure without code for the combination.
 * A material without a kernel of its own, or whose kernel refuses an element, is evaluated by the generic kernel of the
 * gradient measure (the object oriented material at the integration points, see giveGenericMaterialKernelKey); other
 * elements or materials the kernels do not accept stay on the object oriented path.
 *
 * The kernels evaluate BatchLanes elements together, one per SIMD lane: the arrays passed between them interleave
 * the lanes, value k of lane l at [k * BatchLanes + l], so that the loops over the lanes (innermost, of a fixed
 * length, the same operations in every lane) are vectorized. Each lane computes exactly what one element alone would.
 */

/**
 * Number of elements the kernels evaluate together (a group, one element per lane). 4 doubles fill an AVX2 register
 * (two SSE2 registers); a group of 8 was slower in a benchmark of the LSpace stiffness (register pressure).
 */
constexpr int BatchLanes = 4;

/**
 * Attribute of the hot loops of the kernels: compiled twice, for AVX2 and for the baseline instruction set of the
 * build, the version is chosen when the library is loaded (GCC/Clang function multiversioning, x86-64 Linux). The
 * AVX2 version is used without FMA (contracting a * b + c would round differently from the baseline version), so
 * both give the same results.
 */
#if defined( __x86_64__ ) && defined( __linux__ ) && defined( __has_attribute ) && !defined( OOFEM_NO_BATCH_CLONES )
 #if __has_attribute(target_clones)
  #define OOFEM_BATCH_CLONES __attribute__( ( target_clones("avx2", "default") ) )
 #endif
#endif
#ifndef OOFEM_BATCH_CLONES
 #define OOFEM_BATCH_CLONES
#endif

/// Gradient measure produced by an element kernel and accepted by a material kernel.
enum class GradientMeasure {
    SmallStrain3d, ///< Small strain in Voigt notation (xx, yy, zz, yz, xz, xy), 6 components; stress of the same layout.
    PlaneStress,   ///< Small strain of plane stress (xx, yy, xy), 3 components (material mode _PlaneStress); stress xx, yy, xy.
    PlaneStrain,   ///< Small strain of plane strain (xx, yy, zz = 0, xy), 4 components (material mode _PlaneStrain); stress xx, yy, zz, xy.
    /**
     * A scalar field (temperature, humidity) in 3D: its gradient and its value (gx, gy, gz, u), 4 components (material
     * mode _3dHeat); "stress": the flux and the internal source (qx, qy, qz, s). The element forces are
     * -(B^T q + N s) dV; the material stiffness is used in its gradient block only (the conductivity B^T k B).
     */
    ScalarField3d,
    /// A scalar field in 2D (gx, gy, u), 3 components (material mode _2dHeat); "stress" (qx, qy, s), see ScalarField3d.
    ScalarField2d,
};

/// Number of components of a gradient measure (and of the corresponding stress).
constexpr int giveGradientSize(GradientMeasure m)
{
    switch ( m ) {
    case GradientMeasure::SmallStrain3d: return 6;
    case GradientMeasure::PlaneStress: return 3;
    case GradientMeasure::PlaneStrain: return 4;
    case GradientMeasure::ScalarField3d: return 4;
    case GradientMeasure::ScalarField2d: return 3;
    }
    return 0;
}

/// Material mode of the integration points evaluated with a gradient measure.
constexpr MaterialMode giveGradientMaterialMode(GradientMeasure m)
{
    return m == GradientMeasure::SmallStrain3d ? _3dMat : m == GradientMeasure::PlaneStress ? _PlaneStress :
           m == GradientMeasure::PlaneStrain ? _PlaneStrain : m == GradientMeasure::ScalarField3d ? _3dHeat : _2dHeat;
}

/// Reason given by a material kernel for an integration point in another material mode than that of the measure.
constexpr const char *giveOtherMaterialModeReason(GradientMeasure m)
{
    return m == GradientMeasure::SmallStrain3d ? "material mode other than 3D" :
           m == GradientMeasure::PlaneStress ? "material mode other than plane stress" :
           m == GradientMeasure::PlaneStrain ? "material mode other than plane strain" :
           m == GradientMeasure::ScalarField3d ? "material mode other than 3D heat (_3dHeat)" :
           "material mode other than 2D heat (_2dHeat)";
}

/// Name of a gradient measure (for messages and the registration keys of the material kernels).
inline const char *giveGradientMeasureName(GradientMeasure m)
{
    switch ( m ) {
    case GradientMeasure::SmallStrain3d: return "SmallStrain3d";
    case GradientMeasure::PlaneStress: return "PlaneStress";
    case GradientMeasure::PlaneStrain: return "PlaneStrain";
    case GradientMeasure::ScalarField3d: return "ScalarField3d";
    case GradientMeasure::ScalarField2d: return "ScalarField2d";
    }
    return "";
}


/**
 * Key under which the kernel of a material class for a gradient measure is registered (REGISTER_MaterialKernel): the
 * class name of the material (as giveClassName gives it) for SmallStrain3d, "<class name>:<measure name>" for the
 * other measures, e.g. "MisesMat:PlaneStress". A material has one kernel per gradient measure; the BatchManager looks
 * up the kernel for the measure of the element kernel.
 */
inline std::string giveMaterialKernelKey(const char *materialClassName, GradientMeasure m)
{
    if ( m == GradientMeasure::SmallStrain3d ) {
        return materialClassName;
    }
    return std::string(materialClassName) + ":" + giveGradientMeasureName(m);
}


/**
 * Key under which the generic material kernel of a gradient measure is registered (REGISTER_MaterialKernel): the
 * kernel that evaluates the object oriented material at the integration points (StructuralMaterialKernel). The
 * BatchManager takes it for a material without a kernel of its own for the measure, or whose kernel refuses the
 * element. The key is not a class name, so it is not taken for the kernel of a material.
 */
inline std::string giveGenericMaterialKernelKey(GradientMeasure m)
{
    return std::string("<object oriented material, ") + giveGradientMeasureName(m) + ">";
}


/**
 * The elements of the lanes of a group, passed to the material kernel (MaterialKernel::integrate, computeStiffness).
 * Kernels that keep the state in the batch arrays do not need them; a kernel that evaluates the material through the
 * integration points of the elements (the object oriented material, see StructuralMaterialKernel) takes the
 * integration points from them.
 */
struct BatchGroupLanes {
    /// Element of each lane; nullptr for the lanes past the last element of the batch.
    Element *elements [ BatchLanes ];
    /**
     * Whether the element of the lane is evaluated (it exists and the engineering model assembles it). The results
     * of the other lanes are not used, and their temp state is restored by the batch.
     */
    bool active [ BatchLanes ];
};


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
    /// Number of values of the geometry data of an element (see computeGeometry; a group has BatchLanes times more).
    virtual int giveGeometrySize() const = 0;

    /**
     * Whether the kernel computes exactly what the element computes on the object oriented path (its forces and
     * stiffness), for the gradient measure of the kernel.
     * @param reason Reason of a refusal (for the summary of the batches).
     */
    virtual bool accepts(Element &e, std::string &reason) const = 0;
    /// Takes the elements of the batch (all accepted), in the order used by the element index e below.
    virtual void initialize(const std::vector< Element * > &elements) = 0;

    /*
     * The evaluation of a group of BatchLanes elements; all arrays interleave the lanes (value k of lane l at
     * [k * BatchLanes + l]), the sizes below are those of one lane.
     */
    /**
     * Geometry data of a group (giveGeometrySize values per lane, e.g. Jacobians and integration weights at the IPs).
     * @param elements The element indices of the lanes (the same element may fill several lanes).
     */
    virtual void computeGeometry(const int *elements, double *geo) const = 0;
    /// Gradients at the IPs (nip x gradient size) from the element unknowns (number of dofs).
    virtual void computeGradients(const double *geo, const double *ue, double *grad) const = 0;
    /// Element forces (internal forces vector, number of dofs) from the stresses at the IPs (nip x stress size).
    virtual void computeForces(const double *geo, const double *stress, double *fe) const = 0;
    /**
     * Element stiffness (number of dofs squared, row major) from the material stiffness at the IPs (nip x stress
     * size x gradient size, row major).
     * @param symmetric The material stiffness matrices are symmetric (then the element stiffness is).
     */
    virtual void computeStiffness(const double *geo, const double *D, bool symmetric, double *Ke) const = 0;

    /**
     * Whether the kernel evaluates the operation op (see BatchOperation); the default: the internal forces and the
     * stiffness. A kernel supporting BO_InertiaForces, BO_LumpedMass, BO_EffectiveTangent or BO_MatrixProduct
     * implements computeMassTerms and computeMassMatrix, one supporting BO_FieldState computeFieldValues, one
     * supporting BO_SourceTangent computeSourceMatrix (by default computeMassMatrix with the source derivative in place
     * of the mass density).
     */
    virtual bool supports(BatchOperation op) const { return op == BO_InternalForces || op == BO_Tangent; }
    /**
     * Value mode of the element unknowns from which the gradients of the internal forces are computed (the mode the
     * element asks its dofs for): VM_Total by default; the transport elements take VM_TotalIntrinsic (the field at
     * the intermediate time of the step).
     */
    virtual ValueModeType giveUnknownMode() const { return VM_Total; }
    /**
     * Mass (capacity) terms M v of a group from the mass density at the IPs (nip values) and the element velocities v
     * (number of dofs), into fe (number of dofs).
     */
    virtual void computeMassTerms(const double * /*geo*/, const double * /*rho*/, const double * /*v*/,
                                  double * /*fe*/) const { }
    /// Mass (capacity) matrix of a group (number of dofs squared, row major) from the mass density at the IPs.
    virtual void computeMassMatrix(const double * /*geo*/, const double * /*rho*/, double * /*Me*/) const { }
    /**
     * Matrix N^T s N dV of a group (number of dofs squared, row major) from a coefficient s at the IPs (BO_SourceTangent:
     * the source derivative), integrated as the element integrates its material terms; by default as the mass matrix.
     * A kernel that integrates the mass with other points than the material (TransportKernel with capacity points)
     * overrides it.
     */
    virtual void computeSourceMatrix(const double *geo, const double *s, double *Ke) const { this->computeMassMatrix(geo, s, Ke); }
    /**
     * Values of the field at the IPs of a group (nip values, e.g. N u of a scalar field) from the element unknowns
     * ue (number of dofs), as the element computes them for its material statuses (Element::updateInternalState).
     */
    virtual void computeFieldValues(const double * /*ue*/, double * /*values*/) const { }
};


/**
 * Material side of a batch: the constitutive update of one material at arrays of integration points. One object per
 * batch, initialized from the material of its elements.
 *
 * The state of an IP is kept in two arrays: the committed state (of the last converged step, giveCommittedStateSize
 * values) and the temp state (of the current iteration, giveTempStateSize values, including the variables reported
 * by giveVariables). While the object oriented statuses exist, they hold the committed state: pullFromStatus reads
 * it, pushToStatus writes the temp state into the temp values of the status, which the status then commits. A kernel
 * that evaluates the object oriented material (updatesStatuses, e.g. StructuralMaterialKernel) keeps no state in the
 * arrays: the statuses are the storage, updated by the material in integrate.
 *
 * The evaluation (integrate, computeStiffness) works on blocks of BatchLanes IPs (the same IP of the elements of a
 * group) with the lanes interleaved: value k of lane l at [k * BatchLanes + l] of the block. The methods for a single
 * IP take its values at a stride (value k at [k * stride]).
 */
class OOFEM_EXPORT MaterialKernel
{
protected:
    /// First failure code recorded by integrate or computeStiffness (0: none), see recordFailure.
    mutable std::atomic< int >failure { 0 };

    /**
     * Records a failure of the constitutive update (e.g. a state outside the range of the model) from a thread of a
     * parallel region, where the program cannot stop with a message; the first one is kept and raised by
     * raiseFailures after the region.
     * @param code Kernel specific nonzero code, passed to raiseFailure.
     */
    void recordFailure(int code) const
    {
        int none = 0;
        this->failure.compare_exchange_strong(none, code);
    }

    /// Raises the error of a failure code (the default: a generic message).
    virtual void raiseFailure(int code) const
    {
        OOFEM_ERROR("material kernel %s: constitutive update failed (code %d)", this->giveName(), code);
    }

public:
    virtual ~MaterialKernel() { }

    /// Raises the failure recorded since the last call, if any (called after the parallel regions of the batch).
    void raiseFailures() const
    {
        int code = this->failure.exchange(0);
        if ( code ) {
            this->raiseFailure(code);
        }
    }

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
     * Constitutive update at nblocks blocks of BatchLanes integration points: the stresses and the temp state from
     * the gradients and the committed state. Per block: grad and stress gradient size x BatchLanes values, stateC and
     * stateT committed and temp size x BatchLanes values.
     * @param stateC Committed state, nullptr if its size is 0.
     * @param stateT Temp state, written.
     * @param stress Stresses, written.
     * @param lanes Elements of the lanes; the blocks are the default integration rule points of these elements, in order.
     */
    virtual void integrate(int nblocks, const double *grad, const double *stateC, double *stateT, double *stress,
                           TimeStep *tStep, const BatchGroupLanes &lanes) const = 0;
    /**
     * Material stiffness at nblocks blocks of BatchLanes integration points (per block stress size x gradient size x
     * BatchLanes values, row major), for the temp state.
     * @param lanes Elements of the lanes (see integrate).
     * @return Whether the matrices are symmetric.
     */
    virtual bool computeStiffness(int nblocks, const double *stateC, const double *stateT, double *D,
                                  MatResponseMode rmode, TimeStep *tStep, const BatchGroupLanes &lanes) const = 0;

    /// Reads the committed state of an IP from its status (value k into stateC[k * stride]).
    virtual void pullFromStatus(GaussPoint * /*gp*/, double * /*stateC*/, int /*stride*/) const { }
    /**
     * Sets the temp state of an IP from its committed state (as initTempStatus does in a status), after the committed
     * state was read from the statuses (at the creation of the batch, after a restart): the tangent may be assembled
     * before the first constitutive update of a step and reads the temp state. The default does nothing (for kernels
     * without committed state).
     */
    virtual void initTempState(const double * /*stateC*/, double * /*stateT*/, int /*stride*/) const { }
    /**
     * Whether the kernel evaluates the operation op (see BatchOperation); the default: the internal forces and the
     * stiffness. A kernel supporting BO_InertiaForces, BO_LumpedMass, BO_EffectiveTangent or BO_MatrixProduct
     * implements computeMass, one supporting BO_FieldState updateFieldStates, one supporting BO_SourceTangent
     * computeSourceTangent.
     */
    virtual bool supports(BatchOperation op) const { return op == BO_InternalForces || op == BO_Tangent; }
    /**
     * Mass density (capacity) at nblocks blocks of BatchLanes integration points (one value per IP and lane), for the
     * temp state.
     * @param lanes Elements of the lanes (see integrate).
     */
    virtual void computeMass(int /*nblocks*/, const double * /*stateC*/, const double * /*stateT*/, double * /*rho*/,
                             TimeStep * /*tStep*/, const BatchGroupLanes & /*lanes*/) const { }
    /// Writes the temp state of an IP (value k at stateT[k * stride]) into its status (not called if updatesStatuses).
    virtual void pushToStatus(GaussPoint *gp, const double *stateT, int stride) const = 0;
    /**
     * Whether the kernel updates the statuses itself in integrate (it evaluates the object oriented material): then
     * the batch neither pushes the temp state into the statuses nor commits it (pushToStatus, commit).
     */
    virtual bool updatesStatuses() const { return false; }
    /// The committed state that results from committing the temp state of an IP (the default: nothing to keep).
    virtual void commit(const double * /*stateT*/, double * /*stateC*/, int /*stride*/) const { }
    /**
     * Whether the operation op gives a nonzero contribution for the material: a batch skips an operation its material
     * kernel answers false for, as the elements give nothing on the object oriented path. The default: true, except
     * BO_SourceTangent (no internal source), which a kernel with a source enables together with computeSourceTangent.
     */
    virtual bool contributes(BatchOperation op) const { return op != BO_SourceTangent; }
    /**
     * Derivative of the internal source with respect to the field, ds/du (response mode rmode, e.g. IntSource), at
     * nblocks blocks of BatchLanes integration points (one value per IP and lane), for BO_SourceTangent.
     * @param lanes Elements of the lanes (see integrate).
     */
    virtual void computeSourceTangent(int nblocks, const double * /*stateC*/, const double * /*stateT*/,
                                      double *values, MatResponseMode /*rmode*/, TimeStep * /*tStep*/,
                                      const BatchGroupLanes & /*lanes*/) const
    {
        // no internal source
        for ( int k = 0; k < nblocks * BatchLanes; k++ ) {
            values [ k ] = 0.;
        }
    }
    /**
     * Gives the field values at nblocks blocks of BatchLanes integration points (one value per IP and lane, see
     * ElementKernel::computeFieldValues) to the statuses of the active lanes, as the element does on the object
     * oriented path (Element::updateInternalState). Called in parallel regions (different elements).
     * @param lanes Elements of the lanes (see integrate).
     */
    virtual void updateFieldStates(int /*nblocks*/, const double * /*values*/, TimeStep * /*tStep*/,
                                   const BatchGroupLanes & /*lanes*/) const { }
};
} // end namespace oofem
#endif // batchkernels_h
