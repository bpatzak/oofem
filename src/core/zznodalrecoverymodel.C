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

#include "zznodalrecoverymodel.h"
#include "timestep.h"
#include "element.h"
#include "dofmanager.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "feinterpol.h"
#include "mathfem.h"
#include "feinterpol.h"
#include "error.h"
#include "engngm.h"
#include "classfactory.h"
#include "gaussintegrationrule.h"

#include <sstream>
#include <set>
#include <algorithm>
#include <cmath>

#ifdef __MPI_PARALLEL_MODE
 #include "problemcomm.h"
 #include "communicator.h"
#endif

#define ZZNRM_ZERO_VALUE 1.e-12

namespace oofem {
REGISTER_NodalRecoveryModel(ZZNodalRecoveryModel, NodalRecoveryModel :: NRM_ZienkiewiczZhu);
// stype 3: the same model with the consistent N^T N matrix
static bool __dummy_ZZNodalRecoveryModelConsistent OOFEM_ATTR_UNUSED = GiveClassFactory().registerNodalRecoveryModel(
    NodalRecoveryModel :: NRM_ZienkiewiczZhuConsistent,
    [](Domain *d) -> std::unique_ptr< NodalRecoveryModel > { return std::make_unique< ZZNodalRecoveryModel >(d, true); });

ZZNodalRecoveryModel :: ZZNodalRecoveryModel(Domain *d, bool consistent) : NodalRecoveryModel(d), consistent(consistent)
{ }

ZZNodalRecoveryModel :: ~ZZNodalRecoveryModel()
{ }

int
ZZNodalRecoveryModel :: recoverValues(Set elementSet, InternalStateType type, TimeStep *tStep)
{
    int nnodes = domain->giveNumberOfDofManagers();
    IntArray regionNodalNumbers(nnodes);
    // following variable is for better error reporting only
    std :: set< int >unresolvedDofMans;
    // IntArray loc;
    FloatArray lhs, nn, sol;
    FloatMatrix rhs, nsig;


    if ( this->valType == type && this->stateCounter == tStep->giveSolutionStateCounter() ) {
        return 1;
    }

#ifdef __MPI_PARALLEL_MODE
    if ( this->domain->giveEngngModel()->isParallel() ) {
        this->initCommMaps();
    }
#endif

    // clear nodal table
    this->clear();

    int elemNodes;
    int regionValSize;
    int regionDofMans;

    // loop over elements and determine local region node numbering and determine and check nodal values size
    if ( this->initRegionNodeNumbering(regionNodalNumbers, regionDofMans, elementSet) == 0 ) {
        return 0;
    }

    // regionNodalNumbers maps global to region numbers; the inverse is needed to report unresolved dof managers
    IntArray regionToGlobal(regionDofMans);
    for ( int i = 1; i <= nnodes; i++ ) {
        if ( regionNodalNumbers.at(i) ) {
            regionToGlobal.at( regionNodalNumbers.at(i) ) = i;
        }
    }

    bool useConsistent = this->consistent;
#ifdef __MPI_PARALLEL_MODE
    if ( useConsistent && this->domain->giveEngngModel()->isParallel() ) {
        if ( !this->parallelFallbackReported ) {
            OOFEM_WARNING("consistent projection is not available in parallel, the lumped one is used");
            this->parallelFallbackReported = true;
        }
        useConsistent = false;
    }
#endif
    // rows of the consistent N^T N matrix of the region, (column, value) pairs, 0-based
    std :: vector< std :: vector< std :: pair< int, double > > >mrows;
    if ( useConsistent ) {
        mrows.resize(regionDofMans);
    }
    FloatMatrix mnn;

    regionValSize = 0;
    int nSkipped = 0;
    lhs.resize(regionDofMans);
    lhs.zero();
    IntArray elements = elementSet.giveElementList();
    // assemble element contributions
    for ( int i = 1; i <= elements.giveSize(); i++ ) {
        int ielem = elements.at(i);
        ZZNodalRecoveryModelInterface *interface;
        Element *element = domain->giveElement(ielem);

        if ( element->giveParallelMode() != Element_local ) {
            continue;
        }

        // If an element doesn't implement the interface, it is ignored.
        if ( ( interface = static_cast< ZZNodalRecoveryModelInterface * >( element->giveInterface(ZZNodalRecoveryModelInterfaceType) ) ) == NULL ) {
            //abort();
            continue;
        }


        // ask element contributions; skip the element if it does not recognize the value type.
        // In the consistent projection, an element without the consistent matrix contributes its lumped
        // (diagonal, positive) projection, which keeps the system symmetric positive definite.
        bool elementConsistent = false;
        if ( useConsistent && interface->ZZNodalRecoveryMI_computeConsistentNNMatrix(mnn, type) ) {
            if ( !interface->ZZNodalRecoveryMI_computeNValProduct(nsig, type, tStep, this->recoveryFrame) ) {
                continue;
            }
            elementConsistent = true;
        } else if ( !interface->ZZNodalRecoveryMI_computeLumpedProjection(nn, nsig, type, tStep, this->recoveryFrame) ) {
            continue;
        }
        if ( nsig.giveNumberOfColumns() == 0 ) {
            // an empty value is no value: its weight would pull the nodal values towards zero
            continue;
        } else if ( regionValSize == 0 ) {
            regionValSize = nsig.giveNumberOfColumns();
            rhs.resize(regionDofMans, regionValSize);
            rhs.zero();
        } else if ( regionValSize != nsig.giveNumberOfColumns() ) {
            // skip the element as a whole: its values and also its weight in the lumped N^T N, which would
            // otherwise pull the nodal values towards zero (as the nodal averaging, the first size counts)
            nSkipped++;
            continue;
        }

        // assemble contributions
        elemNodes = element->giveNumberOfDofManagers();

        if ( elementConsistent ) {
            // the element matrices may cover only the first dof managers (those with shape functions)
            int nfun = std :: min( { elemNodes, mnn.giveNumberOfRows(), nsig.giveNumberOfRows() } );
            for ( int a = 1; a <= nfun; a++ ) {
                int ra = regionNodalNumbers.at( element->giveDofManager(a)->giveNumber() );
                lhs.at(ra) += mnn.at(a, a);
                for ( int b = 1; b <= nfun; b++ ) {
                    int rb = regionNodalNumbers.at( element->giveDofManager(b)->giveNumber() );
                    mrows [ ra - 1 ].emplace_back(rb - 1, mnn.at(a, b) );
                }
                for ( int j = 1; j <= regionValSize; j++ ) {
                    rhs.at(ra, j) += nsig.at(a, j);
                }
            }
            continue;
        }

        //loc.resize ((elemNodes+elemSides)*regionValSize);
        int eq = 1;
        for ( int elementNode = 1; elementNode <= elemNodes; elementNode++ ) {
            int node = element->giveDofManager(elementNode)->giveNumber();
            if ( useConsistent ) {
                // lumped contribution of an element without the consistent matrix
                int r = regionNodalNumbers.at(node);
                mrows [ r - 1 ].emplace_back(r - 1, nn.at(eq) );
            }
            lhs.at( regionNodalNumbers.at(node) ) += nn.at(eq);
            for ( int j = 1; j <= regionValSize; j++ ) {
                rhs.at(regionNodalNumbers.at(node), j) += nsig.at(eq, j);
            }

            eq++;
        }
    } // end assemble element contributions

    if ( nSkipped ) {
        OOFEM_LOG_RELEVANT("ZZNodalRecoveryModel :: size mismatch for InternalStateType %s, %d elements with values of another size than %d ignored\n",
                           __InternalStateTypeToString(type), nSkipped, regionValSize);
    }

    bool missingDofManContribution = false;
    unresolvedDofMans.clear();
    if ( useConsistent && regionValSize > 0 ) {
        // diagonal threshold relative to the largest one, so that the units of the mesh do not matter
        double maxDiag = 0.0;
        for ( int i = 1; i <= regionDofMans; i++ ) {
            maxDiag = std :: max( maxDiag, lhs.at(i) );
        }
        // merge the duplicate entries of each row; dof managers without contribution get an identity row
        for ( int i = 1; i <= regionDofMans; i++ ) {
            auto &row = mrows [ i - 1 ];
            std :: sort( row.begin(), row.end(), [](const auto &x, const auto &y) { return x.first < y.first; } );
            size_t k = 0;
            for ( size_t m = 0; m < row.size(); m++ ) {
                if ( k > 0 && row [ k - 1 ].first == row [ m ].first ) {
                    row [ k - 1 ].second += row [ m ].second;
                } else {
                    row [ k++ ] = row [ m ];
                }
            }
            row.resize(k);
            if ( !( lhs.at(i) > ZZNRM_ZERO_VALUE * maxDiag ) ) {
                missingDofManContribution = true;
                unresolvedDofMans.insert( regionToGlobal.at(i) );
                row.assign( 1, { i - 1, 1.0 } );
                for ( int j = 1; j <= regionValSize; j++ ) {
                    rhs.at(i, j) = 0.0;
                }
            }
        }
        if ( !this->solveConsistentProjection(mrows, rhs) ) {
            OOFEM_WARNING("InternalStateType %s: conjugate gradients of the consistent projection did not converge", __InternalStateTypeToString(type) );
        }
    }

#ifdef __MPI_PARALLEL_MODE
    if ( this->domain->giveEngngModel()->isParallel() ) {
        this->exchangeDofManValues(lhs, rhs, regionNodalNumbers);
        // a partition without the value takes the size received from its neighbours
        regionValSize = rhs.giveNumberOfColumns();
    }
#endif

    sol.resize(regionDofMans * regionValSize);
    sol.zero();

    // solve for recovered values of active region
    for ( int i = 1; i <= regionDofMans; i++ ) {
        int eq = ( i - 1 ) * regionValSize;
        for ( int j = 1; j <= regionValSize; j++ ) {
            // rhs will be overriden by recovered values
            if ( useConsistent ) {
                sol.at(eq + j) = rhs.at(i, j);
            } else if ( fabs( lhs.at(i) ) > ZZNRM_ZERO_VALUE ) {
                sol.at(eq + j) = rhs.at(i, j) / lhs.at(i);
            } else {
                missingDofManContribution = true;
                sol.at(eq + j) = 0.0;
            }
        }
    }

    if ( missingDofManContribution && !useConsistent ) {
        // regionNodalNumbers maps the domain numbers to the region ones; the message needs the domain numbers
        // (the consistent projection has listed its undetermined dof managers already)
        for ( int inode = 1; inode <= nnodes; inode++ ) {
            int r = regionNodalNumbers.at(inode);
            if ( r && fabs( lhs.at(r) ) <= ZZNRM_ZERO_VALUE ) {
                unresolvedDofMans.insert(inode);
            }
        }
    }

    // update recovered values
    this->updateRegionRecoveredValues(regionNodalNumbers, regionValSize, sol);

    if ( missingDofManContribution ) {
        std :: ostringstream msg;
        // at most 20 nodes, "..." if there are more
        int i = 0;
        for ( int dman: unresolvedDofMans ) {
            if ( ++i > 20 ) {
                msg << "...";
                break;
            }
            msg << this->domain->giveDofManager(dman)->giveLabel() << ' ';
        }
        OOFEM_WARNING("InternalStateType %s: some values of some dofmanagers undetermined (in global numbers) \n[%s]", __InternalStateTypeToString(type), msg.str().c_str());
    }


    this->valType = type;
    this->stateCounter = tStep->giveSolutionStateCounter();
    return 1;
}


bool
ZZNodalRecoveryModel :: solveConsistentProjection(const std :: vector< std :: vector< std :: pair< int, double > > > &rows, FloatMatrix &rhs)
{
    // N^T N is symmetric positive definite and, scaled by its diagonal, well conditioned independently
    // of the mesh size, so Jacobi preconditioned conjugate gradients converge in a few tens of iterations.
    int n = ( int ) rows.size();
    std :: vector< double >diag(n, 0.0), b(n), x(n), r(n), z(n), p(n), mp(n);
    for ( int i = 0; i < n; i++ ) {
        for ( const auto &e : rows [ i ] ) {
            if ( e.first == i ) {
                diag [ i ] = e.second;
            }
        }
    }
    auto mult = [ & ](const std :: vector< double > &v, std :: vector< double > &answer) {
        for ( int i = 0; i < n; i++ ) {
            double s = 0.0;
            for ( const auto &e : rows [ i ] ) {
                s += e.second * v [ e.first ];
            }
            answer [ i ] = s;
        }
    };
    auto dot = [ & ](const std :: vector< double > &u, const std :: vector< double > &v) {
        double s = 0.0;
        for ( int i = 0; i < n; i++ ) {
            s += u [ i ] * v [ i ];
        }
        return s;
    };

    bool converged = true;
    // a mass matrix needs far fewer iterations; the cap bounds the cost if the system is singular
    int maxIter = std :: min(std :: max(100, n), 1000);
    for ( int j = 1; j <= rhs.giveNumberOfColumns(); j++ ) {
        for ( int i = 0; i < n; i++ ) {
            b [ i ] = rhs.at(i + 1, j);
            x [ i ] = b [ i ] / diag [ i ];
        }
        double bnorm = std :: sqrt( dot(b, b) );
        if ( bnorm > 0.0 ) {
            mult(x, mp);
            for ( int i = 0; i < n; i++ ) {
                r [ i ] = b [ i ] - mp [ i ];
                z [ i ] = r [ i ] / diag [ i ];
                p [ i ] = z [ i ];
            }
            double rz = dot(r, z);
            bool done = std :: sqrt( dot(r, r) ) <= 1.e-12 * bnorm;
            for ( int it = 0; it < maxIter && !done; it++ ) {
                mult(p, mp);
                double alpha = rz / dot(p, mp);
                for ( int i = 0; i < n; i++ ) {
                    x [ i ] += alpha * p [ i ];
                    r [ i ] -= alpha * mp [ i ];
                }
                done = std :: sqrt( dot(r, r) ) <= 1.e-12 * bnorm;
                for ( int i = 0; i < n; i++ ) {
                    z [ i ] = r [ i ] / diag [ i ];
                }
                double rzNew = dot(r, z);
                double beta = rzNew / rz;
                rz = rzNew;
                for ( int i = 0; i < n; i++ ) {
                    p [ i ] = z [ i ] + beta * p [ i ];
                }
            }
            converged = converged && done;
        }
        for ( int i = 0; i < n; i++ ) {
            rhs.at(i + 1, j) = bnorm > 0.0 ? x [ i ] : 0.0;
        }
    }
    return converged;
}


bool
ZZNodalRecoveryModelInterface :: ZZNodalRecoveryMI_computeLumpedProjection(FloatArray &lhs, FloatMatrix &rhs, InternalStateType type, TimeStep *tStep,
                                                                        IPValueFrame frame)
{
    this->ZZNodalRecoveryMI_computeNNMatrix(lhs, type);

    // Row-sum lumping as long as all row sums int N_i dV of the interpolation's shape functions are positive
    // (dof managers beyond them, without shape functions, are left to the element's own methods)
    FEInterpolation *interpol = element->giveInterpolation();
    IntegrationRule *iRule = element->giveDefaultIntegrationRulePtr();
    if ( !interpol || !iRule || iRule->giveNumberOfIntegrationPoints() == 0 ) {
        return this->ZZNodalRecoveryMI_computeNValProduct(rhs, type, tStep, frame);
    }
    FloatArray n, n2, val, diag;
    interpol->evalN( n, iRule->getIntegrationPoint(0)->giveNaturalCoordinates(), FEIElementGeometryWrapper(element) );
    int nfun = std :: min( n.giveSize(), lhs.giveSize() );
    double volume = 0.0;
    for ( int i = 1; i <= nfun; i++ ) {
        volume += lhs.at(i);
    }
    bool rowSumsPositive = true;
    for ( int i = 1; i <= nfun; i++ ) {
        rowSumsPositive = rowSumsPositive && lhs.at(i) > 1.e-8 * fabs(volume);
    }
    if ( rowSumsPositive ) {
        return this->ZZNodalRecoveryMI_computeNValProduct(rhs, type, tStep, frame);
    }

    // HRZ lumping: diagonal int N_i^2 dV scaled to preserve the volume, the same weights on the right-hand side.
    // |dV| keeps the weights positive also for rules with a negative weight (4-point triangle rule).
    bool success = true;
    volume = 0.0;
    rhs.clear();
    for ( GaussPoint *gp : *iRule ) {
        double dVsigned = element->computeVolumeAround(gp);
        double dV = fabs(dVsigned);
        interpol->evalN( n, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(element) );
        n2.resize( n.giveSize() );
        for ( int i = 1; i <= n.giveSize(); i++ ) {
            n2.at(i) = n.at(i) * n.at(i);
        }
        diag.add(dV, n2);
        volume += dVsigned;
        if ( !element->giveIPValueInFrame(val, gp, type, tStep, frame) ) {
            success = false;
            continue;
        }
        rhs.plusDyadUnsym(n2, val, dV);
    }

    // an element reporting no volume contributes zeros, as with row-sum lumping
    double c = diag.sum() > 0.0 ? volume / diag.sum() : 0.0;
    lhs = diag;
    lhs.times(c);
    rhs.times(c);
    // one entry per dof manager, as from the row-sum methods
    int ndofman = element->giveNumberOfDofManagers();
    if ( lhs.giveSize() < ndofman ) {
        lhs.resizeWithValues(ndofman);
    }
    if ( rhs.giveNumberOfRows() > 0 && rhs.giveNumberOfRows() < ndofman ) {
        rhs.resizeWithData( ndofman, rhs.giveNumberOfColumns() );
    }
    return success;
}


bool
ZZNodalRecoveryModelInterface :: ZZNodalRecoveryMI_computeConsistentNNMatrix(FloatMatrix &answer, InternalStateType type)
{
    FEInterpolation *interpol = element->giveInterpolation();
    IntegrationRule *defaultRule = element->giveDefaultIntegrationRulePtr();
    if ( !interpol || !defaultRule ) {
        return false;
    }
    // computeVolumeAround is only safe for points on the domain of the element's own rule
    integrationDomain id = interpol->giveIntegrationDomain( element->giveGeometryType() );
    if ( defaultRule->giveIntegrationDomain() != id ) {
        return false;
    }

    // rule exact for N_i N_j on an undistorted element (the element's own rule may be rank deficient)
    int order = 2 * interpol->giveInterpolationOrder();
    GaussIntegrationRule iRule(1, element);
    if ( id == _Wedge ) {
        // setUpIntegrationPoints maps a wedge point count to a fixed triangle rule; set both factors here
        iRule.SetUpPointsOnWedge(iRule.getRequiredNumberOfIntegrationPoints(_Triangle, order),
                                 iRule.getRequiredNumberOfIntegrationPoints(_Line, order), _Unknown);
    } else {
        int nip = iRule.getRequiredNumberOfIntegrationPoints(id, order);
        if ( nip <= 0 ) {
            return false;
        }
        iRule.setUpIntegrationPoints(id, nip, _Unknown);
    }

    FloatArray n;
    answer.clear();
    for ( GaussPoint *gp : iRule ) {
        double dV = element->computeVolumeAround(gp);
        interpol->evalN( n, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(element) );
        if ( answer.giveNumberOfRows() == 0 ) {
            answer.resize( n.giveSize(), n.giveSize() );
            answer.zero();
        }
        answer.plusDyadSymmUpper(n, dV);
    }
    answer.symmetrized();
    return answer.giveNumberOfRows() > 0;
}


bool
ZZNodalRecoveryModelInterface :: ZZNodalRecoveryMI_computeNValProduct(FloatMatrix &answer, InternalStateType type,
                                                                      TimeStep *tStep, IPValueFrame frame)
{  // evaluates N^T sigma over element volume
   // N(nsigma, nsigma*nnodes)
   // Definition : sigmaVector = N * nodalSigmaVector
    FloatArray stressVector, n;
    FEInterpolation *interpol = element->giveInterpolation();
    IntegrationRule *iRule = element->giveDefaultIntegrationRulePtr();
    bool success = true;

    answer.clear();
    for ( GaussPoint *gp: *iRule ) {
        double dV = element->computeVolumeAround(gp);
        //this-> computeStressVector(stressVector, gp, tStep);
        if ( !element->giveIPValueInFrame(stressVector, gp, type, tStep, frame) ) {
          success = false;
          continue;
        }

        interpol->evalN( n, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(element) );
        answer.plusDyadUnsym(n, stressVector, dV);

        //  help.beTProductOf(n,stressVector);
        //  answer.add(help.times(dV));
    }
    return success;
}

void
ZZNodalRecoveryModelInterface :: ZZNodalRecoveryMI_computeNNMatrix(FloatArray &answer, InternalStateType type)
{
    //
    // Returns NTN matrix (lumped) for Zienkiewicz-Zhu
    // The size of N mtrx is (nstresses, nnodes*nstreses)
    // Definition : sigmaVector = N * nodalSigmaVector
    //
    //double volume = 0.0;
    FloatMatrix fullAnswer;
    FloatArray n;
    FEInterpolation *interpol = element->giveInterpolation();
    IntegrationRule *iRule = element->giveDefaultIntegrationRulePtr();

    if ( !interpol ) {
        OOFEM_ERROR( "Element %d not providing interpolation", element->giveNumber() );
    }

    int size = element->giveNumberOfDofManagers();
    fullAnswer.resize(size, size);
    fullAnswer.zero();
    //double pok = 0.0;

    for ( GaussPoint *gp: *iRule ) {
        double dV = element->computeVolumeAround(gp);
        interpol->evalN( n, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(element) );
        fullAnswer.plusDyadSymmUpper(n, dV);
        //pok += ( n.at(1) * dV ); ///@todo What is this? Completely unused.
        //volume += dV;
    }


    fullAnswer.symmetrized();
    answer.resize(size);
    for ( int i = 1; i <= size; i++ ) {
        double sum = 0.0;
        for ( int j = 1; j <= size; j++ ) {
            sum += fullAnswer.at(i, j);
        }

        answer.at(i) = sum;
    }
}


#ifdef __MPI_PARALLEL_MODE

void
ZZNodalRecoveryModel :: exchangeDofManValues(FloatArray &lhs, FloatMatrix &rhs, IntArray &rn)
{
    parallelStruct ls( &lhs, &rhs, &rn);

    // exchange data for shared nodes
    communicator->packAllData(this, & ls, & ZZNodalRecoveryModel :: packSharedDofManData);
    communicator->initExchange(788);
    communicator->unpackAllData(this, & ls, & ZZNodalRecoveryModel :: unpackSharedDofManData);
    communicator->finishExchange();
}

int
ZZNodalRecoveryModel :: packSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm)
{
    int result = 1;
    ProcessCommunicatorBuff *pcbuff = processComm.giveProcessCommunicatorBuff();
    const IntArray &toSendMap = processComm.giveToSendMap();
    int nc = s->rhs->giveNumberOfColumns();

    for ( int inode : toSendMap ) {
        // toSendMap contains all shared dofmans with remote partition
        // one has to check, if particular shared node value is available for given region
        int indx = s->regionNodalNumbers->at( inode );
        if ( indx && nc && s->lhs->at(indx) != 0. ) {
            // pack the number of value components to indicate that for given shared node this is a valid
            // contribution (the receiver must know how many values to read, also if it has no value itself);
            // a node without contribution (zero weight) sends none, so that the receiver does not take its size
            result &= pcbuff->write(nc);
            result &= pcbuff->write( s->lhs->at(indx) );
            for ( int j = 1; j <= nc; j++ ) {
                result &= pcbuff->write( s->rhs->at(indx, j) );
            }

            //printf("[%d] ZZ: Sending data for shred node %d[%d]\n", domain->giveEngngModel()->giveRank(),
            //       inode, domain->giveDofManager(inode)->giveGlobalNumber());
        } else {
            // ok shared node is not in active region (determined by s->regionNodalNumbers)
            result &= pcbuff->write(0);
        }
    }

    return result;
}

int
ZZNodalRecoveryModel :: unpackSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm)
{
    int result = 1;
    int size;
    const IntArray &toRecvMap = processComm.giveToRecvMap();
    ProcessCommunicatorBuff *pcbuff = processComm.giveProcessCommunicatorBuff();
    double value;

    for ( int inode : toRecvMap ) {
        int indx = s->regionNodalNumbers->at( inode );
        // toRecvMap contains all shared dofmans with remote partition
        // one has to check, if particular shared node received contribution is available for given region
        result &= pcbuff->read(size);
        if ( size ) {
            // a valid contribution of "size" value components
            if ( indx && s->rhs->giveNumberOfColumns() == 0 ) {
                // no value in this partition: take the size of the neighbour
                s->rhs->resize(s->lhs->giveSize(), size);
                s->rhs->zero();
            }
            // values of another size than the local ones are read and ignored, with their weight
            bool use = indx && size == s->rhs->giveNumberOfColumns();
            result &= pcbuff->read(value);
            if ( use ) {
                s->lhs->at(indx) += value;
            }

            for ( int j = 1; j <= size; j++ ) {
                result &= pcbuff->read(value);
                if ( use ) {
                    s->rhs->at(indx, j) += value;
                }
            }

            //if (indx) printf("[%d] ZZ: Receiving data for shred node %d[%d]\n", domain->giveEngngModel()->giveRank(),
            //                 inode, domain->giveDofManager(inode)->giveGlobalNumber());
        }
    }

    return result;
}

#endif
} // end namespace oofem
