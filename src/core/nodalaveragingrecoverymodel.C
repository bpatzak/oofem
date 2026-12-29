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

#include "nodalaveragingrecoverymodel.h"
#include "timestep.h"
#include "element.h"
#include "dofmanager.h"
#include "engngm.h"
#include "classfactory.h"
#include "feinterpol.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "node.h"
#include "floatmatrix.h"

#include <algorithm>
#include <cmath>
#include <vector>

#ifdef __MPI_PARALLEL_MODE
 #include "problemcomm.h"
 #include "processcomm.h"
 #include "communicator.h"
#endif

namespace oofem {
REGISTER_NodalRecoveryModel(NodalAveragingRecoveryModel, NodalRecoveryModel :: NRM_NodalAveraging);

namespace {
// Solves A X = B (A small, square) in place by Gaussian elimination with partial pivoting; false if A is singular
// relative to its largest entry (B then holds X)
bool solveSmall(FloatMatrix A, FloatMatrix &B)
{
    const int n = A.giveNumberOfRows(), m = B.giveNumberOfColumns();
    double scale = 0.;
    for ( int i = 1; i <= n; i++ ) {
        for ( int j = 1; j <= n; j++ ) {
            scale = std::max( scale, std::fabs( A.at(i, j) ) );
        }
    }
    for ( int k = 1; k <= n; k++ ) {
        int p = k;
        for ( int i = k + 1; i <= n; i++ ) {
            if ( std::fabs( A.at(i, k) ) > std::fabs( A.at(p, k) ) ) {
                p = i;
            }
        }
        if ( std::fabs( A.at(p, k) ) <= 1.e-12 * scale ) {
            return false;
        }
        if ( p != k ) {
            for ( int j = 1; j <= n; j++ ) {
                std::swap( A.at(k, j), A.at(p, j) );
            }
            for ( int j = 1; j <= m; j++ ) {
                std::swap( B.at(k, j), B.at(p, j) );
            }
        }
        for ( int i = k + 1; i <= n; i++ ) {
            const double f = A.at(i, k) / A.at(k, k);
            for ( int j = k; j <= n; j++ ) {
                A.at(i, j) -= f * A.at(k, j);
            }
            for ( int j = 1; j <= m; j++ ) {
                B.at(i, j) -= f * B.at(k, j);
            }
        }
    }
    for ( int k = n; k >= 1; k-- ) {
        for ( int j = 1; j <= m; j++ ) {
            double s = B.at(k, j);
            for ( int l = k + 1; l <= n; l++ ) {
                s -= A.at(k, l) * B.at(l, j);
            }
            B.at(k, j) = s / A.at(k, k);
        }
    }
    return true;
}
}

NodalAveragingRecoveryModel :: NodalAveragingRecoveryModel(Domain *d) : NodalRecoveryModel(d)
{ }

bool
NodalAveragingRecoveryModel :: fitIPValues(FloatMatrix &coeff, Element *element, InternalStateType type,
                                          TimeStep *tStep, IPValueFrame frame)
{
    FEInterpolation *interp = element->giveInterpolation();
    IntegrationRule *ir = element->giveDefaultIntegrationRulePtr();
    const Element_Geometry_Type egt = element->giveGeometryType();
    if ( !interp || !ir || ir->giveNumberOfIntegrationPoints() == 0 || egt == EGT_Composite || egt == EGT_unknown ) {
        return false;
    }
    // only continuum elements, whose natural coordinates span the space of their interpolation and of the domain
    // (nsd 0 or less: not given, e.g. the transport domains, where only the interpolation is compared: a 2D
    // interpolation outside the xy plane would not be detected there, no such transport element exists):
    // global2local of their nodes is then well defined.
    // Beams, trusses and interface or contact elements in 2D, shells and surface elements in 3D (their nodes outside
    // the plane of a 2D interpolation, or global2local not implemented) are ignored, as without the fit.
    const int nip = ir->giveNumberOfIntegrationPoints();
    const int nc = ir->getIntegrationPoint(0)->giveNaturalCoordinates().giveSize();
    const int nsd = element->giveDomain()->giveNumberOfSpatialDimensions();
    if ( nc != interp->giveNsd(egt) || ( nsd > 0 && nc != nsd ) ) {
        return false;
    }
    // the values and the natural coordinates of the points. The linear fit in the natural coordinates of the points is
    // evaluated at the coordinates global2local gives for the node, which are those of the points in their leading
    // components (e.g. the area coordinates of triangles and tetrahedra)
    std::vector< FloatArray >values(nip);
    int size = 0;
    for ( int i = 0; i < nip; i++ ) {
        GaussPoint *gp = ir->getIntegrationPoint(i);
        if ( !element->giveIPValueInFrame(values [ i ], gp, type, tStep, frame) || values [ i ].giveSize() == 0 ) {
            return false;
        }
        if ( i == 0 ) {
            size = values [ 0 ].giveSize();
        } else if ( values [ i ].giveSize() != size ) {
            return false;
        }
    }
    // least squares with the basis 1, xi_1, ..., xi_nc; with fewer points than coefficients (or points that do not
    // determine a linear function) the constant: the average
    const int nb = nip >= nc + 1 ? nc + 1 : 1;
    FloatMatrix A(nb, nb), b(nb, size);
    FloatArray phi(nb);
    for ( int i = 0; i < nip; i++ ) {
        const FloatArray &xi = ir->getIntegrationPoint(i)->giveNaturalCoordinates();
        phi.at(1) = 1.;
        for ( int k = 2; k <= nb; k++ ) {
            phi.at(k) = xi.at(k - 1);
        }
        for ( int k = 1; k <= nb; k++ ) {
            for ( int l = 1; l <= nb; l++ ) {
                A.at(k, l) += phi.at(k) * phi.at(l);
            }
            for ( int j = 1; j <= size; j++ ) {
                b.at(k, j) += phi.at(k) * values [ i ].at(j);
            }
        }
    }
    if ( nb > 1 ) {
        coeff = b;
        // points on a line (or a plane in 3D) do not determine the linear function: the average
        if ( !solveSmall(A, coeff) ) {
            coeff.resize(1, size);
            for ( int j = 1; j <= size; j++ ) {
                coeff.at(1, j) = b.at(1, j) / nip;
            }
        }
    } else {
        coeff = b;
        coeff.times(1. / nip);
    }
    return true;
}


void
NodalAveragingRecoveryModel :: evaluateFitAtNode(FloatArray &answer, const FloatMatrix &coeff, Element *element, int node)
{
    const int nb = coeff.giveNumberOfRows(), size = coeff.giveNumberOfColumns();
    answer.resize(size);
    for ( int j = 1; j <= size; j++ ) {
        answer.at(j) = coeff.at(1, j);
    }
    if ( nb == 1 ) {
        return;
    }
    FloatArray xi;
    element->giveInterpolation()->global2local( xi, element->giveNode(node)->giveCoordinates(),
                                                FEIElementGeometryWrapper(element) );
    // the return value of global2local (whether the point is inside) is not asked: the nodes lie on the boundary,
    // and some interpolations answer false there; coordinates it cannot give leave the constant term (the average)
    if ( xi.giveSize() < nb - 1 ) {
        return;
    }
    for ( int k = 2; k <= nb; k++ ) {
        for ( int j = 1; j <= size; j++ ) {
            answer.at(j) += coeff.at(k, j) * xi.at(k - 1);
        }
    }
}


NodalAveragingRecoveryModel :: ~NodalAveragingRecoveryModel()
{ }

int
NodalAveragingRecoveryModel :: recoverValues(Set elementSet, InternalStateType type, TimeStep *tStep)
{
    int nnodes = domain->giveNumberOfDofManagers();
    IntArray regionNodalNumbers(nnodes);
    IntArray regionDofMansConnectivity;
    FloatArray lhs, val;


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

    int regionValSize = 0;
    int regionDofMans;

    // loop over elements and determine local region node numbering and determine and check nodal values size
    if ( this->initRegionNodeNumbering(regionNodalNumbers, regionDofMans, elementSet) == 0 ) {
        return 0;
    }

    regionDofMansConnectivity.resize(regionDofMans);
    regionDofMansConnectivity.zero();

    IntArray elements = elementSet.giveElementList();
    // assemble element contributions
    for ( int i = 1; i <= elements.giveSize(); i++ ) {
        int ielem = elements.at(i);
        NodalAveragingRecoveryModelInterface *interface;
        Element *element = domain->giveElement(ielem);

        if ( element->giveParallelMode() != Element_local ) {
            continue;
        }

        // an element without the interface gives the linear fit of its integration point values (see fitIPValues);
        // one that cannot (not a continuum element, no interpolation, no such variable) is ignored
        FloatMatrix fit;
        interface = static_cast< NodalAveragingRecoveryModelInterface * >
                    ( element->giveInterface(NodalAveragingRecoveryModelInterfaceType) );
        if ( !interface && !fitIPValues(fit, element, type, tStep, this->recoveryFrame) ) {
            continue;
        }

        int elemNodes = element->giveNumberOfDofManagers();
        // ask element contributions
        for ( int elementNode = 1; elementNode <= elemNodes; elementNode++ ) {
            int node = element->giveDofManager(elementNode)->giveNumber();
            if ( interface ) {
                interface->NodalAveragingRecoveryMI_computeNodalValue(val, elementNode, type, tStep, this->recoveryFrame);
            } else {
                evaluateFitAtNode(val, fit, element, elementNode);
            }
            // if the element cannot evaluate this variable, it is ignored
            if ( val.giveSize() == 0 ) {
                continue;
            } else if ( regionValSize == 0 ) {
                regionValSize = val.giveSize();
                lhs.resize(regionDofMans * regionValSize);
                lhs.zero();
            } else if ( val.giveSize() != regionValSize ) {
                OOFEM_LOG_RELEVANT("NodalAveragingRecoveryModel :: size mismatch for InternalStateType %s, ignoring all elements that doesn't use the size %d\n", __InternalStateTypeToString(type), regionValSize);
                continue;
            }
            int eq = ( regionNodalNumbers.at(node) - 1 ) * regionValSize;
            for ( int j = 1; j <= regionValSize; j++ ) {
                lhs.at(eq + j) += val.at(j);
            }

            regionDofMansConnectivity.at( regionNodalNumbers.at(node) )++;
        }
    } // end assemble element contributions

#ifdef __MPI_PARALLEL_MODE
    if ( parallel ) {
        this->exchangeDofManValues(lhs, regionDofMansConnectivity, regionNodalNumbers, regionValSize);
    }
#endif

    // solve for recovered values of active region
    for ( int inode = 1; inode <= nnodes; inode++ ) {
        if ( regionNodalNumbers.at(inode) ) {
            int eq = ( regionNodalNumbers.at(inode) - 1 ) * regionValSize;
            int connectivity = regionDofMansConnectivity.at( regionNodalNumbers.at(inode) );
            if ( connectivity > 0 ) {
                for ( int i = 1; i <= regionValSize; i++ ) {
                    lhs.at(eq + i) /= connectivity;
                }
            } else if ( regionValSize ) {
                // one warning per node; the label: the number in the input (the global number in parallel)
                OOFEM_WARNING("values of dofmanager %d undetermined", domain->giveDofManager(inode)->giveLabel());
                for ( int i = 1; i <= regionValSize; i++ ) {
                    lhs.at(eq + i) = 0.0;
                }
            }
        }
    }

    // update recovered values
    this->updateRegionRecoveredValues(regionNodalNumbers, regionValSize, lhs);

    this->valType = type;
    this->stateCounter = tStep->giveSolutionStateCounter();
    return 1;
}

#ifdef __MPI_PARALLEL_MODE

void
NodalAveragingRecoveryModel :: exchangeDofManValues(FloatArray &lhs, IntArray &regionDofMansConnectivity,
                                                    IntArray &regionNodalNumbers, int &regionValSize)
{
    parallelStruct ls( &lhs, &regionDofMansConnectivity, &regionNodalNumbers, regionValSize);

    // exchange data for shared nodes
    communicator->packAllData(this, & ls, & NodalAveragingRecoveryModel :: packSharedDofManData);
    communicator->initExchange(789);
    communicator->unpackAllData(this, & ls, & NodalAveragingRecoveryModel :: unpackSharedDofManData);
    communicator->finishExchange();
    // a partition without the value takes the size received from its neighbours
    regionValSize = ls.regionValSize;
}

int
NodalAveragingRecoveryModel :: packSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm)
{
    int result = 1;
    ProcessCommunicatorBuff *pcbuff = processComm.giveProcessCommunicatorBuff();
    const IntArray &toSendMap = processComm.giveToSendMap();

    for ( int inode : toSendMap ) {
        // toSendMap contains all shared dofmans with remote partition
        // one has to check, if particular shared node value is available for given region
        int indx = s->regionNodalNumbers->at( inode );
        if ( indx && s->regionValSize && s->regionDofMansConnectivity->at(indx) ) {
            // pack the size of the values to indicate that for given shared node this is a valid contribution
            // (the receiver must know how many values to read, also if it has no value itself); a node without
            // contribution sends none, so that the receiver does not take its size
            result &= pcbuff->write(s->regionValSize);
            result &= pcbuff->write( s->regionDofMansConnectivity->at(indx) );
            int eq = ( indx - 1 ) * s->regionValSize;
            for ( int j = 1; j <= s->regionValSize; j++ ) {
                result &= pcbuff->write( s->lhs->at(eq + j) );
            }
        } else {
            // ok shared node is not in active region (determined by s->regionNodalNumbers)
            result &= pcbuff->write(0);
        }
    }

    return result;
}

int
NodalAveragingRecoveryModel :: unpackSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm)
{
    int result = 1;
    int size, intValue;
    const IntArray &toRecvMap = processComm.giveToRecvMap();
    ProcessCommunicatorBuff *pcbuff = processComm.giveProcessCommunicatorBuff();

    for ( int inode : toRecvMap ) {
        int indx = s->regionNodalNumbers->at( inode );
        // toRecvMap contains all shared dofmans with remote partition
        // one has to check, if particular shared node received contribution is available for given region
        result &= pcbuff->read(size);
        if ( size ) {
            // a valid contribution of "size" values
            result &= pcbuff->read(intValue);
            if ( indx && s->regionValSize == 0 ) {
                // no value in this partition: take the size of the neighbour
                s->regionValSize = size;
                s->lhs->resize(s->regionDofMansConnectivity->giveSize() * size);
                s->lhs->zero();
            }
            // values of another size than the local ones are read and ignored
            bool use = indx && size == s->regionValSize;
            if ( use ) {
                s->regionDofMansConnectivity->at(indx) += intValue;
            }

            int eq = ( indx - 1 ) * s->regionValSize;
            for ( int j = 1; j <= size; j++ ) {
                double value;
                result &= pcbuff->read(value);
                if ( use ) {
                    s->lhs->at(eq + j) += value;
                }
            }
        }
    }

    return result;
}

#endif
} // end namespace oofem
