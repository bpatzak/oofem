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

#include "sprnodalrecoverymodel.h"
#include "timestep.h"
#include "element.h"
#include "node.h"
#include "connectivitytable.h"
#include "integrationrule.h"
#include "gausspoint.h"
#include "engngm.h"
#include "classfactory.h"

#ifdef __MPI_PARALLEL_MODE
 #include "processcomm.h"
 #include "problemcomm.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <list>

namespace oofem {
namespace {
/// The local coordinates axes (x - center) of the patch fit, over the components of the center (the coordinates of
/// nodes and integration points may have two or three components; a missing component counts as zero)
void patchCoordinates(FloatArray &answer, const FloatArray &x, const FloatArray &center, const FloatMatrix &axes)
{
    const int n = center.giveSize();
    answer.resize(n);
    answer.zero();
    for ( int j = 1; j <= n; j++ ) {
        const double d = ( j <= x.giveSize() ? x.at(j) : 0. ) - center.at(j);
        for ( int i = 1; i <= n; i++ ) {
            answer.at(i) += axes.at(i, j) * d;
        }
    }
}

/// The number of coordinates the polynomial of the patch type uses.
int givePatchDimension(SPRPatchType type)
{
    switch ( type ) {
    case SPRPatchType_2dxy:
    case SPRPatchType_2dquadratic:
        return 2;
    case SPRPatchType_3dBiLin:
    case SPRPatchType_3dBiQuadratic:
        return 3;
    default:
        return 0;
    }
}
}
REGISTER_NodalRecoveryModel(SPRNodalRecoveryModel, NodalRecoveryModel :: NRM_SPR);

SPRNodalRecoveryModel :: SPRNodalRecoveryModel(Domain *d) : NodalRecoveryModel(d)
{ }

SPRNodalRecoveryModel :: ~SPRNodalRecoveryModel()
{ }

int
SPRNodalRecoveryModel :: recoverValues(Set elementSet, InternalStateType type, TimeStep *tStep)
{
    int nnodes = domain->giveNumberOfDofManagers();
    IntArray regionNodalNumbers(nnodes);
    IntArray patchElems, dofManToDetermine, pap;
    FloatArray dofManValues;
    IntArray dofManPatchCount;

    if ( ( this->valType == type ) && ( this->stateCounter == tStep->giveSolutionStateCounter() ) ) {
        return 1;
    }

#ifdef __MPI_PARALLEL_MODE
    bool parallel = this->domain->giveEngngModel()->isParallel();
    if ( parallel ) {
        this->initCommMaps();
    }
#endif

    // clear nodal table
    this->clear();

    int regionValSize;
    int regionDofMans;


    regionValSize = 0;
    // loop over elements and determine local region node numbering and determine and check nodal values size
    if ( this->initRegionNodeNumbering(regionNodalNumbers, regionDofMans, elementSet) == 0 ) {
        return 0;
    }

    SPRPatchType regType = this->determinePatchType(elementSet);

    dofManPatchCount.resize(regionDofMans);
    dofManPatchCount.zero();


    //pap = patch assembly points
    this->determinePatchAssemblyPoints(pap, regType, elementSet);

    // first pass: fit the patches. A patch with enough values whose integration points do not determine the
    // polynomial (e.g. the two side-by-side quadrilaterals with 2x2 points at an edge of the mesh, whose points lie
    // on two lines only) is dropped from the assembly points: as a boundary node, its nodes are then determined by
    // the neighbouring patches whose elements it shares (initPatch adds them). A patch with too few values (of
    // elements that do not have the value) stays an assembly point that determines nothing: its nodes must not get
    // values extrapolated from other elements. (A boundary assembly point that determinePatchAssemblyPoints made
    // regular for a node with too few integration points is dropped too when singular: that node may then stay
    // undetermined, with a warning.)
    struct PatchFit {
        bool fitted;
        FloatMatrix a;
        FloatArray center;
        FloatMatrix axes;
    };
    std::vector< PatchFit >fits;
    IntArray keptPap;
    int nSkipped = 0;
    const int neq = this->giveNumberOfUnknownPolynomialCoefficients(regType);
    for ( int papNumber: pap ) {
        PatchFit fit;
        int nValues = 0;
        this->initPatchElements(patchElems, papNumber, elementSet);
        fit.fitted = this->computePatch(fit.a, fit.center, fit.axes, nValues, patchElems, regionValSize, nSkipped, regType, type, tStep);
        if ( fit.fitted || nValues < neq ) {
            fits.push_back( std::move(fit) );
            keptPap.followedBy(papNumber);
        }
    }

    // second pass: the nodes each fitted patch determines, with the dropped assembly points left to their neighbours
    for ( int ipap = 1; ipap <= keptPap.giveSize(); ipap++ ) {
        const PatchFit &fit = fits [ ipap - 1 ];
        if ( !fit.fitted ) {
            continue;
        }
        this->initPatch(patchElems, dofManToDetermine, keptPap, keptPap.at(ipap), elementSet);
        if ( dofManValues.isEmpty() ) {
            dofManValues.resize(regionDofMans * regionValSize);
            dofManValues.zero();
        }
        this->determineValuesFromPatch(dofManValues, dofManPatchCount, regionNodalNumbers,
                                       dofManToDetermine, fit.a, fit.center, fit.axes, regType);
    }

    if ( nSkipped ) {
        OOFEM_LOG_RELEVANT("SPRNodalRecoveryModel :: size mismatch for InternalStateType %s, integration point values of another size than %d ignored\n",
                           __InternalStateTypeToString(type), regionValSize);
    }
    if ( dofManValues.isEmpty() ) {
        // no patch determined: all values undetermined (zero)
        dofManValues.resize(regionDofMans * regionValSize);
        dofManValues.zero();
    }

#ifdef __MPI_PARALLEL_MODE
    if ( parallel ) {
        this->exchangeDofManValues(dofManValues, dofManPatchCount, regionNodalNumbers, regionValSize);
    }
#endif

    // average  recovered values of active region
    bool abortFlag = false;
    for ( int i = 1; i <= nnodes; i++ ) {
        if ( regionNodalNumbers.at(i) &&
            ( ( domain->giveDofManager(i)->giveParallelMode() == DofManager_local ) ||
             ( domain->giveDofManager(i)->giveParallelMode() == DofManager_shared ) ) ) {
            int eq = ( regionNodalNumbers.at(i) - 1 ) * regionValSize;
            if ( dofManPatchCount.at( regionNodalNumbers.at(i) ) ) {
                for ( int j = 1; j <= regionValSize; j++ ) {
                    dofManValues.at(eq + j) /= dofManPatchCount.at( regionNodalNumbers.at(i) );
                }
            } else if ( regionValSize ) {
                // no warning when no element of the region has the value (as ZZ and the nodal averaging)
                // the label: the number in the input (the global number in parallel)
                OOFEM_WARNING("values of %s in dofmanager %d undetermined", __InternalStateTypeToString(type), domain->giveDofManager(i)->giveLabel());

                for ( int j = 1; j <= regionValSize; j++ ) {
                    dofManValues.at(eq + j) = 0.0;
                }
                //abortFlag = true;
            }
        }

        if ( abortFlag ) {
            abort();
        }
    }

    // update recovered values (once, after all nodes are averaged)
    this->updateRegionRecoveredValues(regionNodalNumbers, regionValSize, dofManValues);

    this->valType = type;
    this->stateCounter = tStep->giveSolutionStateCounter();
    return 1;
}

void
SPRNodalRecoveryModel :: determinePatchAssemblyPoints(IntArray &pap, SPRPatchType regType, Set &elementSet)
{
    int idofMan, ndofMan = domain->giveNumberOfDofManagers();
    int ielem;
    int npap, ipap, count, neq, nip;
    IntArray dofManFlags(ndofMan);
    IntArray elemPap;
    SPRNodalRecoveryModelInterface *interface;
    Element *element;
    const IntArray *papDofManConnectivity;
    enum { papStatus_noPap, papStatus_regular, papStatus_boundary, papStatus_littleNIPs };

    // init all dof man statuses
    for ( idofMan = 1; idofMan <= ndofMan; idofMan++ ) {
        dofManFlags.at(idofMan) = papStatus_noPap;
    }

    IntArray elements = elementSet.giveElementList();
    // assign all possible paps with corresponding count
    for ( int i = 1; i <= elements.giveSize(); i++ ) {
        ielem = elements.at(i);
        element = domain->giveElement(ielem);

        if ( element->giveParallelMode() != Element_local ) {
            continue;
        }

        if ( ( interface = static_cast< SPRNodalRecoveryModelInterface * >( element->giveInterface(SPRNodalRecoveryModelInterfaceType) ) ) ) {
            interface->SPRNodalRecoveryMI_giveSPRAssemblyPoints(elemPap);
            npap = elemPap.giveSize();
            for ( ipap = 1; ipap <= npap; ipap++ ) {
                dofManFlags.at( elemPap.at(ipap) ) = papStatus_regular;
            }
        }
    }

    // after loop all possible paps (patch assembly points) will have papStatus_regular flag

    // but we now have to skip those pap reported by elements, which have not enough integration points
    // to determine the least square fit of patch
    // and also we mark those dofManagers which are on boundary

    neq = this->giveNumberOfUnknownPolynomialCoefficients(regType);
    for ( idofMan = 1; idofMan <= ndofMan; idofMan++ ) {
        // mark boundary dofManagers
        if ( domain->giveDofManager(idofMan)->isBoundary() ) {
            dofManFlags.at(idofMan) = papStatus_boundary;
        }

        nip = 0;
        if ( dofManFlags.at(idofMan) != papStatus_noPap ) {
            papDofManConnectivity = domain->giveConnectivityTable()->giveDofManConnectivityArray(idofMan);
            for ( ielem = 1; ielem <= papDofManConnectivity->giveSize(); ielem++ ) {
                element = domain->giveElement( papDofManConnectivity->at(ielem) );

                if ( element->giveParallelMode() != Element_local ) {
                    continue;
                }

                if ( elementSet.hasElement( element->giveNumber() ) ) {
                    if ( ( interface = static_cast< SPRNodalRecoveryModelInterface * >( element->giveInterface(SPRNodalRecoveryModelInterfaceType) ) ) ) {
                        nip += interface->SPRNodalRecoveryMI_giveNumberOfIP();
                    }
                }
            }

            if ( nip < neq ) {
                // this pap has not enough integration points to determine patch polynomial
                // reset its count to zero
                dofManFlags.at(idofMan) =  papStatus_littleNIPs;
            }
        }
    }

    //
    // generally boundary pap can be removed from pap list
    // if their value can be determined from other paps
    // and if they are  not the last resort to determine other dofManagers values (for example those with little nips).
    //
    //
    // here only test if paps with papStatus_littleNIPs can be determined using regular paps (papStatus_regular)
    // or the boundary paps must be employed. In such case these boundary paps are marked as regular ones
    // to force paches to be assembled.
    //
    bool foundRegularPap, foundBoundaryPap, abort_flag = false;
    // loop over boundary candidates to remove and try to confirm whether they can be removed
    for ( idofMan = 1; idofMan <= ndofMan; idofMan++ ) {
        foundRegularPap = foundBoundaryPap = false;
        if ( dofManFlags.at(idofMan) == papStatus_littleNIPs ) {
            papDofManConnectivity = domain->giveConnectivityTable()->giveDofManConnectivityArray(idofMan);
            for ( ielem = 1; ielem <= papDofManConnectivity->giveSize(); ielem++ ) {
                // try to determine if they can be determined from surronuding elements paps
                element = domain->giveElement( papDofManConnectivity->at(ielem) );

                if ( element->giveParallelMode() != Element_local ) {
                    continue;
                }

                if ( !elementSet.hasElement( element->giveNumber() ) ) {
                    continue;
                }

                if ( ( interface = static_cast< SPRNodalRecoveryModelInterface * >( element->giveInterface(SPRNodalRecoveryModelInterfaceType) ) ) ) {
                    interface->SPRNodalRecoveryMI_giveSPRAssemblyPoints(elemPap);
                    npap = elemPap.giveSize();
                    for ( ipap = 1; ipap <= npap; ipap++ ) {
                        // skip other dofMans with littleNIPs
                        if ( dofManFlags.at( elemPap.at(ipap) ) == papStatus_littleNIPs ) {
                            continue;
                        }

                        if ( dofManFlags.at( elemPap.at(ipap) ) == papStatus_regular ) {
                            foundRegularPap = true;
                        } else if ( dofManFlags.at( elemPap.at(ipap) ) == papStatus_boundary ) {
                            foundBoundaryPap = true;
                        }
                    }
                }
            }

            if ( foundRegularPap ) {
                continue;         // can be determined from regular pap - ok
            }

            // boundary dof man can be removed <= can be determined
            if ( foundBoundaryPap ) {
                // try the last possibility-> determine its value from boundary patches
                // mark boundaryPap as regulars -> they can be used to assemble patch (they have enough nips)
                for ( ielem = 1; ielem <= papDofManConnectivity->giveSize(); ielem++ ) {
                    element = domain->giveElement( papDofManConnectivity->at(ielem) );
                    if ( !elementSet.hasElement( element->giveNumber() ) ) {
                        continue;
                    }

                    if ( ( interface = static_cast< SPRNodalRecoveryModelInterface * >( element->giveInterface(SPRNodalRecoveryModelInterfaceType) ) ) ) {
                        interface->SPRNodalRecoveryMI_giveSPRAssemblyPoints(elemPap);
                        npap = elemPap.giveSize();
                        for ( ipap = 1; ipap <= npap; ipap++ ) {
                            if ( dofManFlags.at( elemPap.at(ipap) ) == papStatus_boundary ) {
                                // change status to regular pap
                                dofManFlags.at( elemPap.at(ipap) ) = papStatus_regular;
                            }
                        }
                    }
                }
            } else {
                // if the pap with papStatus_littleNIPs status found, which values could not be determined using
                // regular pap or boundary pap then we are unable to determine such value
                if ( dofManFlags.at(idofMan) == papStatus_littleNIPs ) {
                    OOFEM_WARNING("unable to determine dofMan %d\n", idofMan);
                    //abort_flag = true;
                }
            }
        }
    }

    if ( abort_flag ) {
        abort();
    }


    count = 0;
    // count regular paps - those for which patch will be assembled
    for ( idofMan = 1; idofMan <= ndofMan; idofMan++ ) {
        if ( dofManFlags.at(idofMan) ==  papStatus_regular ) {
            count++;
        }
    }

    pap.resize(count);
    count = 0;
    for ( idofMan = 1; idofMan <= ndofMan; idofMan++ ) {
        if ( dofManFlags.at(idofMan) ==  papStatus_regular ) {
            pap.at(++count) = idofMan;
        }
    }
}


void
SPRNodalRecoveryModel :: initPatchElements(IntArray &patchElems, int papNumber, Set &elementSet)
{
    const IntArray *papDofManConnectivity = domain->giveConnectivityTable()->giveDofManConnectivityArray(papNumber);
    patchElems.clear();
    for ( int ielem: *papDofManConnectivity ) {
        if ( domain->giveElement(ielem)->giveParallelMode() == Element_local && elementSet.hasElement(ielem) ) {
            patchElems.followedBy(ielem);
        }
    }
}


void
SPRNodalRecoveryModel :: initPatch(IntArray &patchElems, IntArray &dofManToDetermine,
                                   IntArray &pap, int papNumber, Set &elementSet)
{
    int ndofman, count, patchElements, j, includes, npap, ipap;
    std :: list< int >dofManToDetermineList;
    SPRNodalRecoveryModelInterface *interface;
    IntArray toDetermine, toDetermine2, elemPap, papInv;
    Element *element;

    this->initPatchElements(patchElems, papNumber, elementSet);
    patchElements = patchElems.giveSize();

    // Invert the pap array for faster access later
    ndofman = this->domain->giveNumberOfDofManagers();
    papInv.resize(ndofman);
    papInv.zero();
    for ( int i = 1; i <= pap.giveSize(); ++i ) {
        papInv.at( pap.at(i) ) = 1;
    }

    // determine dofManagers which values will be determined by this patch
    // first add those required by elements participating in patch
    dofManToDetermine.clear();
    for (int ielem = 1; ielem <= patchElements; ielem++ ) {
        element = domain->giveElement( patchElems.at(ielem) );

        if ( element->giveParallelMode() != Element_local ) {
            continue;
        }

        if ( ( interface = static_cast< SPRNodalRecoveryModelInterface * >( element->giveInterface(SPRNodalRecoveryModelInterfaceType) ) ) ) {
            // add element reported dofMans for pap dofMan
            interface->SPRNodalRecoveryMI_giveDofMansDeterminedByPatch(toDetermine, papNumber);
            for ( int i = 1; i <= toDetermine.giveSize(); i++ ) {
                includes = 0;
                // test if INCLUDED
                for ( int dman: dofManToDetermineList ) {
                    if ( dman == toDetermine.at(i) ) {
                        includes = 1;
                    }
                }

                if ( !includes ) {
                    dofManToDetermineList.push_back( toDetermine.at(i) );
                }

                // determine those dofManagers which are not reported by elements,
                // but their values shoud be determined from this patch
                // Example include pap DofMans with connectivity 1
                interface->SPRNodalRecoveryMI_giveSPRAssemblyPoints(elemPap);
                npap = elemPap.giveSize();
                for ( ipap = 1; ipap <= npap; ipap++ ) {
                    // test if element reported SPRAssembly point is not global assembly point
                    // then determine this point from this patch
                    if ( papInv.at( elemPap.at(ipap) ) ==  0 ) {
                        includes = 0;
                        // test if INCLUDED
                        for ( int dman: dofManToDetermineList ) {
                            if ( dman == elemPap.at(ipap) ) {
                                includes = 1;
                            }
                        }

                        if ( !includes ) {
                            dofManToDetermineList.push_back( elemPap.at(ipap) );
                        }

                        // add also all dofManagers which are reported by element for this Assembly node
                        interface->SPRNodalRecoveryMI_giveDofMansDeterminedByPatch( toDetermine2, elemPap.at(ipap) );
                        for ( j = 1; j <= toDetermine2.giveSize(); j++ ) {
                            includes = 0;
                            // test if INCLUDED
                            for ( int dman: dofManToDetermineList ) {
                                if ( dman == toDetermine2.at(j) ) {
                                    includes = 1;
                                }
                            }

                            if ( !includes ) {
                                dofManToDetermineList.push_back( toDetermine2.at(j) );
                            }
                        }
                    }
                }
            }
        }
    } // end loop over patch elements

    // transform set to dofManToDetermine array
    count = (int)dofManToDetermineList.size();

    dofManToDetermine.resize(count);

    count = 0;
    for ( int dman: dofManToDetermineList ) {
        dofManToDetermine.at(++count) = dman;
    }
}


bool
SPRNodalRecoveryModel :: computePatch(FloatMatrix &a, FloatArray &center, FloatMatrix &axes, int &nValues, IntArray &patchElems,
                                      int &regionValSize, int &nSkipped, SPRPatchType regType, InternalStateType type,
                                      TimeStep *tStep)
{
    const int neq = this->giveNumberOfUnknownPolynomialCoefficients(regType);
    FloatArray ipVal, P;
    Coordinates coords;

    // the integration points of the patch elements with the value: their coordinates and values
    std::vector< FloatArray >points, values;
    for ( int ielem = 1; ielem <= patchElems.giveSize(); ielem++ ) {
        Element *element = domain->giveElement( patchElems.at(ielem) );
        if ( element->giveInterface(SPRNodalRecoveryModelInterfaceType) ) {
            IntegrationRule *iRule = element->giveDefaultIntegrationRulePtr();
            for ( GaussPoint *gp: *iRule ) {
                // points without the value, or with a value of another size, must not enter the fit at all:
                // zero values with their polynomial terms would pull the fit towards zero (as the nodal
                // averaging, the first size counts)
                if ( !element->giveIPValueInFrame(ipVal, gp, type, tStep, this->recoveryFrame) || ipVal.isEmpty() ) {
                    continue;
                } else if ( regionValSize == 0 ) {
                    regionValSize = ipVal.giveSize();
                } else if ( ipVal.giveSize() != regionValSize ) {
                    nSkipped++;
                    continue;
                }
                element->computeGlobalCoordinates( coords, gp->giveSubPatchCoordinates() );
                points.emplace_back(coords);
                values.push_back(ipVal);
            } // end loop over nip
        }
    } // end loop over elements

    nValues = ( int ) points.size();
    if ( nValues < neq ) {
        // the least squares fit is undetermined (singular A)
        return false;
    }

    // the polynomial in the principal axes of the points (relative to their center), each scaled by the extent of the
    // points along it: an elongated or rotated patch becomes a square one
    const int dim = givePatchDimension(regType);
    if ( dim == 0 ) {
        return false;
    }
    center.resize(dim);
    center.zero();
    for ( const auto &p : points ) {
        for ( int i = 1; i <= std::min( dim, p.giveSize() ); i++ ) {
            center.at(i) += p.at(i) / nValues;
        }
    }
    FloatMatrix unit(dim, dim), C(dim, dim), v;
    unit.beUnitMatrix();
    FloatArray local, eval;
    for ( const auto &p : points ) {
        patchCoordinates(local, p, center, unit);
        C.plusDyadSymmUpper(local, 1.);
    }
    C.symmetrized();
    // the eigenvectors (columns of v, orthonormal); the return value is not used, as by the other callers: the
    // native jaco_ returns 0 also on success (it stops with an error when it does not converge)
    C.jaco_(eval, v, 12);
    FloatArray extent(dim);
    for ( const auto &p : points ) {
        patchCoordinates(local, p, center, unit);
        for ( int i = 1; i <= dim; i++ ) {
            double xi = 0.;
            for ( int j = 1; j <= dim; j++ ) {
                xi += v.at(j, i) * local.at(j);
            }
            extent.at(i) = std::max( extent.at(i), std::fabs(xi) );
        }
    }
    const double emax = extent.at( extent.giveIndexMaxElem() );
    if ( emax <= 0. ) {
        return false; // all points at one place
    }
    axes.resize(dim, dim);
    axes.zero();
    bool droppedAxis = false;
    for ( int i = 1; i <= dim; i++ ) {
        // an axis along which the points do not extend (beyond rounding: flat shell patches in the 3D linear
        // polynomial, collinear points in a 2D one) gets the coordinate zero at all points and nodes, so that the
        // fit is that of the remaining coordinates; scaling its rounding noise would add a term fitted to noise
        if ( extent.at(i) > 1.e-8 * emax ) {
            for ( int j = 1; j <= dim; j++ ) {
                axes.at(i, j) = v.at(j, i) / extent.at(i);
            }
        } else {
            droppedAxis = true;
        }
    }

    FloatMatrix A(neq, neq), rhs(neq, regionValSize);
    for ( int ip = 0; ip < nValues; ip++ ) {
        patchCoordinates(local, points [ ip ], center, axes);
        this->computePolynomialTerms(P, local, regType);
        for ( int j = 1; j <= neq; j++ ) {
            for ( int k = 1; k <= regionValSize; k++ ) {
                rhs.at(j, k) += P.at(j) * values [ ip ].at(k);
            }
            for ( int k = 1; k <= neq; k++ ) {
                A.at(j, k) += P.at(j) * P.at(k);
            }
        }
    }

    // A can still be singular when the points do not determine the polynomial (points on two lines for a
    // quadratic). It is scaled by its diagonal, D^-1/2 A D^-1/2 (unit diagonal; the solution is D^-1/2 times that
    // of the scaled system), and solved by Gaussian elimination with partial pivoting with an absolute pivot
    // tolerance: a singular patch gives pivots at rounding level, a regular one of order 0.1-1
    FloatArray dsqrt(neq);
    for ( int j = 1; j <= neq; j++ ) {
        if ( A.at(j, j) == 0. ) {
            if ( !droppedAxis ) {
                // a term zero at all points without a dropped axis (a mixed term of points on the axes only):
                // the points do not determine it
                return false;
            }
            // a term of a dropped axis (zero at all points, its row and column zero): its coefficient is zero
            A.at(j, j) = 1.;
        }
        dsqrt.at(j) = std::sqrt( A.at(j, j) );
    }
    for ( int j = 1; j <= neq; j++ ) {
        for ( int k = 1; k <= neq; k++ ) {
            A.at(j, k) /= dsqrt.at(j) * dsqrt.at(k);
        }
        for ( int k = 1; k <= regionValSize; k++ ) {
            rhs.at(j, k) /= dsqrt.at(j);
        }
    }
    a = rhs;
    for ( int k = 1; k <= neq; k++ ) {
        int p = k;
        for ( int i = k + 1; i <= neq; i++ ) {
            if ( std::fabs( A.at(i, k) ) > std::fabs( A.at(p, k) ) ) {
                p = i;
            }
        }
        if ( std::fabs( A.at(p, k) ) <= 1.e-10 ) {
            return false;
        }
        if ( p != k ) {
            for ( int j = 1; j <= neq; j++ ) {
                std::swap( A.at(k, j), A.at(p, j) );
            }
            for ( int j = 1; j <= regionValSize; j++ ) {
                std::swap( a.at(k, j), a.at(p, j) );
            }
        }
        for ( int i = k + 1; i <= neq; i++ ) {
            const double f = A.at(i, k) / A.at(k, k);
            for ( int j = k; j <= neq; j++ ) {
                A.at(i, j) -= f * A.at(k, j);
            }
            for ( int j = 1; j <= regionValSize; j++ ) {
                a.at(i, j) -= f * a.at(k, j);
            }
        }
    }
    for ( int k = neq; k >= 1; k-- ) {
        for ( int j = 1; j <= regionValSize; j++ ) {
            double sum = a.at(k, j);
            for ( int l = k + 1; l <= neq; l++ ) {
                sum -= A.at(k, l) * a.at(l, j);
            }
            a.at(k, j) = sum / A.at(k, k);
        }
    }
    for ( int k = 1; k <= neq; k++ ) {
        for ( int j = 1; j <= regionValSize; j++ ) {
            a.at(k, j) /= dsqrt.at(k);
        }
    }
    return true;
}

void
SPRNodalRecoveryModel :: determineValuesFromPatch(FloatArray &dofManValues, IntArray &dofManCount,
                                                  IntArray &regionNodalNumbers, IntArray &dofManToDetermine,
                                                  const FloatMatrix &a, const FloatArray &center, const FloatMatrix &axes,
                                                  SPRPatchType type)
{
    int ndofMan = dofManToDetermine.giveSize();
    FloatArray P, vals, local;

    for ( int dofMan = 1; dofMan <= ndofMan; dofMan++ ) {
        // the coordinates of computePatch
        patchCoordinates(local, domain->giveNode( dofManToDetermine.at(dofMan) )->giveCoordinates(), center, axes);
        this->computePolynomialTerms(P, local, type);
        vals.beTProductOf(a, P);

        // assemble values
        int eq = ( regionNodalNumbers.at( dofManToDetermine.at(dofMan) ) - 1 ) * vals.giveSize();
        for ( int i = 1; i <= vals.giveSize(); i++ ) {
            dofManValues.at(eq + i) += vals.at(i);
        }

        dofManCount.at( regionNodalNumbers.at( dofManToDetermine.at(dofMan) ) )++;
    }
}

void
SPRNodalRecoveryModel :: computePolynomialTerms(FloatArray &P, const FloatArray &coords, SPRPatchType type)
{
    if ( type == SPRPatchType_2dxy ) {
        P.resize(3);
        P.at(1) = 1.0;
        P.at(2) = coords.at(1);
        P.at(3) = coords.at(2);
    } else if ( type == SPRPatchType_3dBiLin ) {
        P.resize(4);
        P.at(1) = 1.0;
        P.at(2) = coords.at(1);
        P.at(3) = coords.at(2);
        P.at(4) = coords.at(3);
    } else if ( type == SPRPatchType_2dquadratic ) {
        P.resize(6);
        P.at(1) = 1.0;
        P.at(2) = coords.at(1);
        P.at(3) = coords.at(2);
        P.at(4) = coords.at(1) * coords.at(2);
        P.at(5) = coords.at(1) * coords.at(1);
        P.at(6) = coords.at(2) * coords.at(2);
    } else if ( type == SPRPatchType_3dBiQuadratic ) {
        P.resize(10);
        P.at(1) = 1.0;
        P.at(2) = coords.at(1);
        P.at(3) = coords.at(2);
        P.at(4) = coords.at(3);
        P.at(5) = coords.at(1) * coords.at(1);
        P.at(6) = coords.at(1) * coords.at(2);
        P.at(7) = coords.at(1) * coords.at(3);
        P.at(8) = coords.at(2) * coords.at(2);
        P.at(9) = coords.at(2) * coords.at(3);
        P.at(10) = coords.at(3) * coords.at(3);
    } else {
        OOFEM_ERROR("unknown regionType");
    }
}

int
SPRNodalRecoveryModel :: giveNumberOfUnknownPolynomialCoefficients(SPRPatchType regType)
{
    if ( regType == SPRPatchType_2dxy ) {
        return 3;
    } else if ( regType == SPRPatchType_3dBiLin ) {
        return 4;
    } else if ( regType == SPRPatchType_2dquadratic ) {
        return 6;
    } else if ( regType == SPRPatchType_3dBiQuadratic ) {
        return 10;
    } else {
        return 0;
    }
}


SPRPatchType SPRNodalRecoveryModel :: determinePatchType(Set &elementList)
{
    // the patch type of the first element with the interface: elements without it (e.g. interface elements or
    // beams in the region) do not take part in the recovery and must not abort it
    const IntArray &elements = elementList.giveElementList();
    if ( elements.isEmpty() ) {
        OOFEM_ERROR("empty region set");
    }
    for ( int ielem: elements ) {
        auto *interface = static_cast< SPRNodalRecoveryModelInterface * >( domain->giveElement(ielem)->giveInterface(SPRNodalRecoveryModelInterfaceType) );
        if ( interface ) {
            return interface->SPRNodalRecoveryMI_givePatchType();
        }
    }
    OOFEM_WARNING("no element of the region supports the superconvergent patch recovery, it has no nodal values");
    return SPRPatchType_none;
}



#ifdef __MPI_PARALLEL_MODE

void
SPRNodalRecoveryModel :: exchangeDofManValues(FloatArray &dofManValues, IntArray &dofManPatchCount,
                                              IntArray &regionNodalNumbers, int &regionValSize)
{
    parallelStruct ls( &dofManValues, &dofManPatchCount, &regionNodalNumbers, regionValSize);

    // exchange data for shared nodes
    communicator->packAllData(this, & ls, & SPRNodalRecoveryModel :: packSharedDofManData);
    communicator->initExchange(789);
    communicator->unpackAllData(this, & ls, & SPRNodalRecoveryModel :: unpackSharedDofManData);
    communicator->finishExchange();
    // a partition without the value takes the size received from its neighbours
    regionValSize = ls.regionValSize;
}

int
SPRNodalRecoveryModel :: packSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm)
{
    int result = 1;
    ProcessCommunicatorBuff *pcbuff = processComm.giveProcessCommunicatorBuff();
    const IntArray &toSendMap = processComm.giveToSendMap();

    for ( int inode : toSendMap ) {
        // toSendMap contains all shared dofmans with remote partition
        // one has to check, if particular shared node value is available for given region
        int indx = s->regionNodalNumbers->at( inode );
        if ( indx && s->regionValSize && s->dofManPatchCount->at(indx) ) {
            // pack the size of the values to indicate that for given shared node this is a valid contribution
            // (the receiver must know how many values to read, also if it has no value itself), then the
            // number of patches summed in the values
            result &= pcbuff->write(s->regionValSize);
            result &= pcbuff->write( s->dofManPatchCount->at(indx) );
            int eq = ( indx - 1 ) * s->regionValSize;
            for ( int j = 1; j <= s->regionValSize; j++ ) {
                result &= pcbuff->write( s->dofManValues->at(eq + j) );
            }
        } else {
            // ok shared node is not in active region (determined by s->regionNodalNumbers)
            result &= pcbuff->write(0);
        }
    }

    return result;
}

int
SPRNodalRecoveryModel :: unpackSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm)
{
    int result = 1;
    int size, count;
    const IntArray &toRecvMap = processComm.giveToRecvMap();
    ProcessCommunicatorBuff *pcbuff = processComm.giveProcessCommunicatorBuff();

    for ( int inode : toRecvMap ) {
        int indx = s->regionNodalNumbers->at( inode );
        // toRecvMap contains all shared dofmans with remote partition
        // one has to check, if particular shared node received contribution is available for given region
        result &= pcbuff->read(size);
        if ( size ) {
            // a valid contribution: "size" values summed over "count" patches
            result &= pcbuff->read(count);
            if ( indx && s->regionValSize == 0 ) {
                // no value in this partition: take the size of the neighbour
                s->regionValSize = size;
                s->dofManValues->resize(s->dofManPatchCount->giveSize() * size);
                s->dofManValues->zero();
            }
            // values of another size than the local ones are read and ignored
            bool use = indx && size == s->regionValSize;
            int eq = ( indx - 1 ) * s->regionValSize;
            for ( int j = 1; j <= size; j++ ) {
                double value;
                result &= pcbuff->read(value);
                if ( use ) {
                    s->dofManValues->at(eq + j) += value;
                }
            }

            if ( use ) {
                s->dofManPatchCount->at(indx) += count;
            }
        }
    }

    return result;
}

#endif


void
SPRQuadraticQuadInterface :: SPRNodalRecoveryMI_giveSPRAssemblyPoints(IntArray &pap)
{
    pap.resize(4);
    for ( int i = 1; i <= 4; i++ ) {
        pap.at(i) = this->element->giveNode(i)->giveNumber();
    }
}


void
SPRQuadraticQuadInterface :: SPRNodalRecoveryMI_giveDofMansDeterminedByPatch(IntArray &answer, int pap)
{
    // the midpoints of the two edges of corner i: edge i (i, i+1) is node 4 + i, edge i - 1 node 4 + (i + 2) % 4 + 1
    const int nnodes = this->element->giveNumberOfDofManagers();
    for ( int i = 1; i <= 4; i++ ) {
        if ( this->element->giveNode(i)->giveNumber() == pap ) {
            answer = { pap, this->element->giveNode(4 + i)->giveNumber(), this->element->giveNode(4 + ( i + 2 ) % 4 + 1)->giveNumber() };
            if ( nnodes >= 9 ) {
                answer.followedBy( this->element->giveNode(9)->giveNumber() );
            }
            return;
        }
    }
    OOFEM_ERROR("node %d is not a corner of element %d", pap, this->element->giveNumber() );
}


int
SPRQuadraticQuadInterface :: SPRNodalRecoveryMI_giveNumberOfIP()
{
    return this->element->giveDefaultIntegrationRulePtr()->giveNumberOfIntegrationPoints();
}

} // end namespace oofem
