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

#include "problemcomm.h"
#include "intarray.h"
#include "error.h"
#include "engngm.h"
#include "element.h"
#include "dofmanager.h"
#include "dof.h"
#include "domain.h"

#ifdef __USE_MPI
 #include <mpi.h>
#endif

#include <algorithm>
#include <functional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#define  __VERBOSE_PARALLEL

namespace oofem {
ProblemCommunicator :: ProblemCommunicator(EngngModel *emodel, CommunicatorBuff *b, int rank, int size) :
    Communicator(emodel, b, rank, size)
{
    this->initialized = false;
}


ProblemCommunicator :: ~ProblemCommunicator()
{ }


NodeCommunicator :: NodeCommunicator(EngngModel *emodel, CommunicatorBuff *b, int rank, int size) : 
    ProblemCommunicator(emodel, b, rank, size)
{ }

ElementCommunicator :: ElementCommunicator(EngngModel *emodel, CommunicatorBuff *b, int rank, int size) : 
    ProblemCommunicator(emodel, b, rank, size)
{ }

void
NodeCommunicator :: setUpCommunicationMaps(EngngModel *pm, bool excludeSelfCommFlag, bool forceReinit)
{
#ifdef __VERBOSE_PARALLEL
    VERBOSEPARALLEL_PRINT("NodeCommunicator :: setUpCommunicationMaps", "Setting up communication maps", rank);
#endif

    if ( !forceReinit && initialized ) {
        return;
    }

    Domain *domain = pm->giveDomain(1);
    int nnodes = domain->giveNumberOfDofManagers();
    int size = this->processComms.size();
    //
    // receive and send maps are same and are assembled locally
    // using DofManager's partition lists.
    //

    IntArray domainNodeSendCount(size);

    for ( int i = 1; i <= nnodes; i++ ) {
        DofManager *dman = domain->giveDofManager(i);
        const IntArray *partitionList = dman->givePartitionList();
        if ( dman->giveParallelMode() == DofManager_shared ) {
            for ( int j = 1; j <= partitionList->giveSize(); j++ ) {
                if ( !( excludeSelfCommFlag && ( this->rank == partitionList->at(j) ) ) ) {
                    domainNodeSendCount.at(partitionList->at(j) + 1)++;
                }
            }
        }
    }

    // build maps simultaneously
    IntArray pos(size);
    std :: vector< IntArray >maps( size );
    for ( int i = 0; i < size; i++ ) {
        maps [ i ].resize( domainNodeSendCount.at ( i + 1 ) );
    }


    for ( int i = 1; i <= nnodes; i++ ) {
        DofManager *dman = domain->giveDofManager(i);
        // if combination node & element cut can occur, test for shared DofMan mode
        const IntArray *partitionList = dman->givePartitionList();
        if ( dman->giveParallelMode() == DofManager_shared ) {
            for ( int j = 1; j <= partitionList->giveSize(); j++ ) {
                int partition = partitionList->at(j);
                if ( !( excludeSelfCommFlag && ( this->rank == partition ) ) ) {
                    maps [ partition ].at( ++pos.at(partition + 1) ) = i;
                }
            }
        }
    }

    // set up domain communicators maps
    for ( int i = 0; i < size; i++ ) {
        this->setProcessCommunicatorToSendArry(this->giveProcessCommunicator(i), maps [ i ]);
        this->setProcessCommunicatorToRecvArry(this->giveProcessCommunicator(i), maps [ i ]);
        //this->giveDomainCommunicator(i)->setToSendArry (this->engngModel, maps[i]);
        //this->giveDomainCommunicator(i)->setToRecvArry (this->engngModel, maps[i]);
    }

    initialized = true;
}


void
ElementCommunicator :: setUpCommunicationMaps(EngngModel *pm,  bool excludeSelfCommFlag, bool forceReinit)
{
#ifdef __VERBOSE_PARALLEL
    VERBOSEPARALLEL_PRINT("ElementCommunicator :: setUpCommunicationMaps", "Setting up communication maps", rank);
#endif

    if ( !forceReinit && initialized ) {
        return;
    }

    OOFEM_LOG_RELEVANT("[%d] ElementCommunicator :: Setting up communication maps\n", rank);

    Domain *domain = pm->giveDomain(1);
    int size = this->processComms.size();
    
    /*
     * Initially, each partition knows for which nodes a receive
     * is needed (and can therefore compute easily the recv map),
     * but does not know for which nodes it should send data to which
     * partition. Hence, the communication setup is performed by
     * broadcasting "send request" lists of nodes for which
     * a partition expects to receive data (ie. of those nodes
     * which the partition uses, but does not own) to all
     * collaborating processes. The "send request" list are
     * converted into send maps.
     */

    // receive maps can be build locally,
    // but send maps should be assembled from broadcasted lists (containing
    // expected receive nodes) of remote partitions.

    // first build local receive map
    IntArray domainNodeRecvCount(size);
    int domainRecvListSize = 0, domainRecvListPos = 0;
    int nelems;
    int result = 1;

    nelems = domain->giveNumberOfElements();
    for ( int i = 1; i <= nelems; i++ ) {
        Element *element = domain->giveElement(i);
        const IntArray *partitionList = element->givePartitionList();
        if ( element->giveParallelMode() == Element_remote ) {
            // size of partitionList should be 1 <== only ine master
            for ( int j = 1; j <= partitionList->giveSize(); j++ ) {
                if ( !( excludeSelfCommFlag && ( this->rank == partitionList->at(j) ) ) ) {
                    domainRecvListSize++;
                    domainNodeRecvCount.at(partitionList->at(j) + 1)++;
                }
            }
        }
    }

    // build maps simultaneously
    IntArray pos(size);
    std :: vector< IntArray >maps( size );
    for ( int i = 0; i < size; i++ ) {
        maps [ i ].resize( domainNodeRecvCount.at ( i + 1 ) );
    }

    // allocate also domain receive list to be broadcasted
    IntArray domainRecvList(domainRecvListSize);

    if ( domainRecvListSize ) {
        for ( int i = 1; i <= nelems; i++ ) {
            // test if element is remote one
            Element *element = domain->giveElement(i);
            if ( element->giveParallelMode() == Element_remote ) {
                domainRecvList.at(++domainRecvListPos) = element->giveGlobalNumber();

                const IntArray *partitionList = element->givePartitionList();
                // size of partitionList should be 1 <== only ine master
                for ( int j = 1; j <= partitionList->giveSize(); j++ ) {
                    if ( !( excludeSelfCommFlag && ( this->rank == partitionList->at(j) ) ) ) {
                        int partition = partitionList->at(j);
                        maps [ partition ].at( ++pos.at(partition + 1) ) = i;
                    }
                }
            }
        }
    }

    // set up domains recv communicator maps
    for ( int i = 0; i < size; i++ ) {
        this->setProcessCommunicatorToRecvArry(this->giveProcessCommunicator(i), maps [ i ]);
        //this->giveDomainCommunicator(i)->setToRecvArry(this->engngModel, maps [ i ]);
    }


#ifdef __VERBOSE_PARALLEL
    for ( int i = 0; i < size; i++ ) {
        fprintf(stderr, "domain %d-%d: domainCommRecvsize is %d\n", rank, i, this->giveProcessCommunicator(i)->giveToRecvMap().giveSize() );
        printf("domain %d-%d: reecv map:", rank, i);
        this->giveProcessCommunicator(i)->giveToRecvMap().printYourself();
    }
#endif


    // to assemble send maps, we must analyze broadcasted remote domain send lists
    // and we must also broadcast our send list.

#ifdef __VERBOSE_PARALLEL
    VERBOSEPARALLEL_PRINT("ProblemCommunicator::setUpCommunicationMaps", "Remote Element-cut broadcasting started", rank);
#endif


    StaticCommunicationBuffer commBuff(MPI_COMM_WORLD);
    IntArray remoteDomainRecvList;
    IntArray toSendMap;
    int localExpectedSize, globalRecvSize;
    int sendMapPos, sendMapSize, globalDofManNum;

    // determine the size of receive buffer using AllReduce operation
#ifndef IBM_MPI_IMPLEMENTATION
    localExpectedSize = domainRecvList.givePackSize(commBuff);
#else
    localExpectedSize = domainRecvList.givePackSize(commBuff) + 1;
#endif


#ifdef __USE_MPI
    result = MPI_Allreduce(& localExpectedSize, & globalRecvSize, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if ( result != MPI_SUCCESS ) {
        OOFEM_ERROR("MPI_Allreduce failed");
    }

#else
WARNING: NOT SUPPORTED MESSAGE PARSING LIBRARY
#endif

#ifdef __VERBOSE_PARALLEL
    VERBOSEPARALLEL_PRINT("ProblemCommunicator::setUpCommunicationMaps", "Finished reducing receiveBufferSize", rank);
#endif


    // resize to fit largest received message
    commBuff.resize(globalRecvSize);

    // resize toSend map to max possible size
    toSendMap.resize(globalRecvSize);

    for ( int i = 0; i < size; i++ ) { // loop over domains
        commBuff.init();
        if ( i == rank ) {
            //current domain has to send its receive list to all domains
            // broadcast domainRecvList

#ifdef __VERBOSE_PARALLEL
            VERBOSEPARALLEL_PRINT("ProblemCommunicator::setUpCommunicationMaps", "Broadcasting own send list", rank);
#endif

            domainRecvList.storeYourself(commBuff);
            result = commBuff.bcast(i);
            if ( result != MPI_SUCCESS ) {
                OOFEM_ERROR("commBuff broadcast failed");
            }

#ifdef __VERBOSE_PARALLEL
            VERBOSEPARALLEL_PRINT("ProblemCommunicator::setUpCommunicationMaps", "Broadcasting own send list finished", rank);
#endif
        } else {
#ifdef __VERBOSE_PARALLEL
            OOFEM_LOG_DEBUG("[process rank %3d]: %-30s: Receiving broadcasted send map from partition %3d\n",
                            rank, "ProblemCommunicator :: unpackAllData", i);
#endif
            // receive broadcasted lists
            result = commBuff.bcast(i);
            if ( result != MPI_SUCCESS ) {
                OOFEM_ERROR("commBuff broadcast failed");
            }

#ifdef __VERBOSE_PARALLEL
            OOFEM_LOG_DEBUG("[process rank %3d]: %-30s: Receiving broadcasted send map from partition %3d finished\n",
                            rank, "ProblemCommunicator :: unpackAllData", i);
#endif


            // unpack remote receive list
            if ( remoteDomainRecvList.restoreYourself(commBuff) != CIO_OK ) {
                OOFEM_ERROR("unpack remote receive list failed");
            }

            // find if remote elements are in local partition
            // if yes add them into send map for correcponding i-th partition
            sendMapPos = 0;
            sendMapSize = 0;
            // determine sendMap size
            for ( int j = 1; j <= nelems; j++ ) { // loop over local elements
                Element *element = domain->giveElement(j);
                if ( element->giveParallelMode() == Element_local ) {
                    globalDofManNum = element->giveGlobalNumber();
                    // test id globalDofManNum is in remoteDomainRecvList
                    if ( remoteDomainRecvList.findFirstIndexOf(globalDofManNum) ) {
                        sendMapSize++;
                    }
                }
            }

            toSendMap.resize(sendMapSize);

            for ( int j = 1; j <= nelems; j++ ) { // loop over local elements
                Element *element = domain->giveElement(j);
                if ( element->giveParallelMode() == Element_local ) {
                    globalDofManNum = element->giveGlobalNumber();
                    // test id globalDofManNum is in remoteDomainRecvList
                    if ( remoteDomainRecvList.findFirstIndexOf(globalDofManNum) ) {
                        // add this local DofManager number to sed map for active partition
                        toSendMap.at(++sendMapPos) = j;
                    }
                }
            } // end loop over local DofManagers

            // set send map to i-th process communicator
            this->setProcessCommunicatorToSendArry(this->giveProcessCommunicator(i), toSendMap);

#ifdef __VERBOSE_PARALLEL
            fprintf(stderr, "domain %d-%d: domainCommSendsize is %d\n", rank, i, this->giveProcessCommunicator(i)->giveToSendMap().giveSize() );
            printf("domain %d-%d: send map:", rank, i);
            this->giveProcessCommunicator(i)->giveToSendMap().printYourself();

#endif


            //this->giveDomainCommunicator(i)->setToSendArry (this->engngModel, toSendMap);
        } // end receiving broadcasted lists

#ifdef __VERBOSE_PARALLEL
        VERBOSEPARALLEL_PRINT("ProblemCommunicator::setUpCommunicationMaps", "Receiving broadcasted send maps finished", rank);
#endif
    } // end loop over domains

    initialized = true;
}

RemoteDofManCommunicator :: RemoteDofManCommunicator(EngngModel *emodel, CommunicatorBuff *b, int rank, int size) :
    NodeCommunicator(emodel, b, rank, size)
{ }


/**
 * Signature of the packed dofs of a dof manager: their number and a hash of their ids and boundary conditions, in the
 * order of the dof manager (the order of EngngModel::packDofManagers). Input properties only, so the equation
 * numbering need not exist yet. The initial conditions are not compared: the models take them from the originals.
 */
static void giveDofSignature(DofManager *dman, int &count, int &hash)
{
    unsigned int h = 0;
    count = 0;
    for ( Dof *dof : *dman ) {
        if ( dof->isPrimaryDof() ) {
            count++;
            h = h * 31u + ( unsigned int ) dof->giveDofID();
            h = h * 31u + ( unsigned int ) dof->giveBcId();
        }
    }
    hash = ( int ) ( h & 0x7fffffffu );
}

/**
 * Hash of the nodal loads of a dof manager and of its slave dofs (dof ids, the global numbers of the dof managers of
 * their masters and the ids of the master dofs; not the weights): the loads of a mirror are not assembled (the rows are
 * its owner's), and its slaves must be those of its original.
 */
static int giveLoadAndSlaveSignature(DofManager *dman)
{
    unsigned int h = 0;
    for ( int load : *dman->giveLoadArray() ) {
        h = h * 31u + ( unsigned int ) load;
    }
    IntArray masters, masterIds;
    for ( Dof *dof : *dman ) {
        if ( dof->isPrimaryDof() ) {
            continue;
        }
        h = h * 31u + 7u * ( unsigned int ) dof->giveDofID();
        dof->giveMasterDofManArray(masters);
        for ( int m : masters ) {
            h = h * 31u + ( unsigned int ) dman->giveDomain()->giveDofManager(m)->giveGlobalNumber();
        }
        dof->giveDofIDs(masterIds);
        for ( int id : masterIds ) {
            h = h * 31u + ( unsigned int ) id;
        }
    }
    return ( int ) ( h & 0x7fffffffu );
}

/**
 * Description of an element at an element cut (an element with a remote dof manager), appended to answer:
 * its global number, a hash of its class, its material and cross section numbers, its dof managers (global number,
 * and the partition owning it if it is a remote dof manager, -1 otherwise) and its body and boundary loads, preceded
 * by the length of the record.
 */
static void appendCutElementRecord(std :: vector< int > &answer, Element *elem)
{
    std :: vector< int > rec;
    rec.push_back( elem->giveGlobalNumber() );
    rec.push_back( ( int ) ( std :: hash< std :: string >{}( elem->giveClassName() ) & 0x7fffffffu ) );
    rec.push_back( elem->giveMaterialNumber() );
    rec.push_back( elem->giveCrossSectionNumber() );
    rec.push_back( elem->giveNumberOfDofManagers() );
    for ( int k = 1; k <= elem->giveNumberOfDofManagers(); k++ ) {
        DofManager *dman = elem->giveDofManager(k);
        rec.push_back( dman->giveGlobalNumber() );
        // the owner of a remote dof manager (a malformed partition list is reported by the caller)
        const IntArray *partitions = dman->givePartitionList();
        rec.push_back( dman->giveParallelMode() == DofManager_remote && partitions->giveSize() == 1 ? partitions->at(1) : -1 );
    }
    rec.push_back( elem->giveBodyLoadList().giveSize() );
    for ( int l : elem->giveBodyLoadList() ) {
        rec.push_back(l);
    }
    rec.push_back( elem->giveBoundaryLoadList().giveSize() );
    for ( int l : elem->giveBoundaryLoadList() ) {
        rec.push_back(l);
    }
    answer.push_back( ( int ) rec.size() );
    answer.insert( answer.end(), rec.begin(), rec.end() );
}


void
RemoteDofManCommunicator :: setUpCommunicationMaps(EngngModel *pm, bool excludeSelfCommFlag, bool forceReinit)
{
    if ( !forceReinit && initialized ) {
        return;
    }

    Domain *domain = pm->giveDomain(1);
    int ndofman = domain->giveNumberOfDofManagers();
    int size = this->processComms.size();
    std :: string problem; // the first inconsistency found in this partition

    // receive maps: the remote dof managers by the partition of their original; the requests (global number, owner,
    // dof count, dof signature, load and slave signature)
    std :: vector< std :: vector< int > > recvMaps(size), sendMaps(size);
    std :: vector< int > requests;
    for ( int i = 1; i <= ndofman; i++ ) {
        DofManager *dman = domain->giveDofManager(i);
        if ( dman->giveParallelMode() != DofManager_remote ) {
            continue;
        }
        const IntArray *partitions = dman->givePartitionList();
        int owner = partitions->giveSize() == 1 ? partitions->at(1) : -1;
        if ( owner < 0 || owner >= size || owner == this->rank ) {
            if ( problem.empty() ) {
                problem = "remote dof manager " + std :: to_string( dman->giveGlobalNumber() ) + " of partition " +
                          std :: to_string(this->rank) + " needs exactly one other partition in its partition list";
            }
            continue;
        }
        int count, hash;
        giveDofSignature(dman, count, hash);
        recvMaps [ owner ].push_back(i);
        requests.insert(requests.end(), { dman->giveGlobalNumber(), owner, count, hash, giveLoadAndSlaveSignature(dman) });
    }

    // all requests to all partitions
    int nreq = ( int ) requests.size();
    std :: vector< int > counts(size), displs(size);
    MPI_Allgather(& nreq, 1, MPI_INT, counts.data(), 1, MPI_INT, pm->giveParallelComm());
    int total = 0;
    for ( int p = 0; p < size; p++ ) {
        displs [ p ] = total;
        total += counts [ p ];
    }
    std :: vector< int > allRequests( std :: max(total, 1) );
    MPI_Allgatherv(requests.data(), nreq, MPI_INT, allRequests.data(), counts.data(), displs.data(), MPI_INT, pm->giveParallelComm());
    // the same in all partitions, so that the exchanges can be skipped collectively
    this->active = total > 0;

    // send maps: the originals here (local or shared dof managers) of the requests addressed to this partition
    std :: unordered_map< int, int > originals; // global number -> local number
    for ( int i = 1; i <= ndofman; i++ ) {
        DofManager *dman = domain->giveDofManager(i);
        dofManagerParallelMode mode = dman->giveParallelMode();
        if ( mode == DofManager_local || mode == DofManager_shared ) {
            originals [ dman->giveGlobalNumber() ] = i;
        }
    }
    for ( int p = 0; p < size; p++ ) {
        if ( p == this->rank ) {
            continue;
        }
        for ( int k = displs [ p ]; k < displs [ p ] + counts [ p ]; k += 5 ) {
            if ( allRequests [ k + 1 ] != this->rank ) {
                continue;
            }
            auto it = originals.find(allRequests [ k ]);
            if ( it == originals.end() ) {
                if ( problem.empty() ) {
                    problem = "partition " + std :: to_string(p) + " has dof manager " + std :: to_string(allRequests [ k ]) +
                              " as a remote one of partition " + std :: to_string(this->rank) + ", which does not own it";
                }
                continue;
            }
            int count, hash;
            giveDofSignature(domain->giveDofManager(it->second), count, hash);
            if ( count != allRequests [ k + 2 ] || hash != allRequests [ k + 3 ] ) {
                if ( problem.empty() ) {
                    problem = "dof manager " + std :: to_string(allRequests [ k ]) + " has other dofs or boundary conditions in "
                              "partition " + std :: to_string(this->rank) + " than its remote copy in partition " +
                              std :: to_string(p);
                }
                continue;
            }
            if ( giveLoadAndSlaveSignature( domain->giveDofManager(it->second) ) != allRequests [ k + 4 ] ) {
                if ( problem.empty() ) {
                    problem = "dof manager " + std :: to_string(allRequests [ k ]) + " has other nodal loads or slave dofs "
                              "in partition " + std :: to_string(this->rank) + " than its remote copy in partition " +
                              std :: to_string(p);
                }
                continue;
            }
            sendMaps [ p ].push_back(it->second);
        }
    }

    // the elements at the cut: every partition holding one must have the same element (dof managers, class, material,
    // cross section, loads); the owner of each of its remote dof managers must hold it (the owner assembles the rows of
    // the dof manager from its own elements); and no two partitions holding it may share one of its dof managers
    // (the shared rows are summed over the partitions, the element would count twice)
    // Every partition describes all its elements connected to a mirrored dof manager (remote in some partition, known
    // from the requests), so that the partitions holding such an element see each other's records.
    std :: unordered_set< int > mirrored; // global numbers of the dof managers with a remote copy somewhere
    for ( int k = 0; k < total; k += 5 ) {
        mirrored.insert(allRequests [ k ]);
    }
    std :: vector< int > records;
    std :: unordered_map< int, Element * > elements; // global number -> local element
    for ( auto &elem : domain->giveElements() ) {
        if ( elem->giveParallelMode() != Element_local ) {
            continue;
        }
        elements [ elem->giveGlobalNumber() ] = elem.get();
        for ( int k = 1; k <= elem->giveNumberOfDofManagers(); k++ ) {
            if ( mirrored.count( elem->giveDofManager(k)->giveGlobalNumber() ) ) {
                appendCutElementRecord(records, elem.get());
                break;
            }
        }
    }
    int nrec = ( int ) records.size();
    MPI_Allgather(& nrec, 1, MPI_INT, counts.data(), 1, MPI_INT, pm->giveParallelComm());
    total = 0;
    for ( int p = 0; p < size; p++ ) {
        displs [ p ] = total;
        total += counts [ p ];
    }
    std :: vector< int > allRecords( std :: max(total, 1) );
    MPI_Allgatherv(records.data(), nrec, MPI_INT, allRecords.data(), counts.data(), displs.data(), MPI_INT, pm->giveParallelComm());
    for ( int p = 0; p < size && problem.empty(); p++ ) {
        if ( p == this->rank ) {
            continue;
        }
        for ( int k = displs [ p ]; k < displs [ p ] + counts [ p ] && problem.empty(); k += 1 + allRecords [ k ] ) {
            const int *r = & allRecords [ k + 1 ];
            int egn = r [ 0 ], nd = r [ 4 ];
            auto it = elements.find(egn);
            if ( it == elements.end() ) {
                for ( int j = 0; j < nd; j++ ) {
                    if ( r [ 5 + 2 * j + 1 ] == this->rank ) {
                        problem = "partition " + std :: to_string(p) + " has element " + std :: to_string(egn) +
                                  " at the cut, connected to dof manager " + std :: to_string(r [ 5 + 2 * j ]) +
                                  " owned by partition " + std :: to_string(this->rank) + ", which does not hold the element "
                                  "(the owner of a dof manager must hold all elements connected to it)";
                        break;
                    }
                }
                continue;
            }
            Element *elem = it->second;
            std :: vector< int > mine;
            appendCutElementRecord(mine, elem);
            // the same element, apart from which of its dof managers are remote (and where)
            bool same = mine [ 0 ] == allRecords [ k ] && nd == elem->giveNumberOfDofManagers();
            for ( int j = 0; same && j < 5 + 2 * nd; j++ ) {
                same = ( j >= 5 && ( j - 5 ) % 2 == 1 ) || mine [ 1 + j ] == r [ j ];
            }
            for ( int j = 5 + 2 * nd; same && j < allRecords [ k ]; j++ ) {
                same = mine [ 1 + j ] == r [ j ];
            }
            if ( !same ) {
                problem = "element " + std :: to_string(egn) + " at the cut differs between partitions " +
                          std :: to_string(this->rank) + " and " + std :: to_string(p) +
                          " (dof managers, class, material, cross section or loads)";
                break;
            }
            for ( int j = 1; j <= nd; j++ ) {
                DofManager *dman = elem->giveDofManager(j);
                if ( dman->giveParallelMode() == DofManager_shared && dman->givePartitionList()->findFirstIndexOf(p) > 0 ) {
                    problem = "element " + std :: to_string(egn) + " at the cut is held by partitions " +
                              std :: to_string(this->rank) + " and " + std :: to_string(p) + ", which share its dof manager " +
                              std :: to_string( dman->giveGlobalNumber() ) + " (its contributions would be added twice)";
                    break;
                }
            }
        }
    }

    // fail on all partitions (an error on one partition only would leave the others waiting)
    int bad = !problem.empty(), anyBad = 0;
    MPI_Allreduce(& bad, & anyBad, 1, MPI_INT, MPI_MAX, pm->giveParallelComm());
    if ( anyBad ) {
        if ( bad ) {
            OOFEM_ERROR("element cut partitioning: %s", problem.c_str());
        }
        OOFEM_ERROR("element cut partitioning: inconsistent remote dof managers in another partition");
    }

    // number of primary dofs of the dof managers of a map (an upper bound of the values packed for them)
    auto primaryDofs = [ domain ](const std :: vector< int > &map) {
        int count = 0;
        for ( int i : map ) {
            for ( Dof *dof : *domain->giveDofManager(i) ) {
                count += dof->isPrimaryDof() ? 1 : 0;
            }
        }
        return count;
    };
    for ( int p = 0; p < size; p++ ) {
        IntArray send( ( int ) sendMaps [ p ].size() ), recv( ( int ) recvMaps [ p ].size() );
        for ( int k = 0; k < send.giveSize(); k++ ) {
            send [ k ] = sendMaps [ p ] [ k ];
        }
        for ( int k = 0; k < recv.giveSize(); k++ ) {
            recv [ k ] = recvMaps [ p ] [ k ];
        }
        this->setProcessCommunicatorToSendArry(this->giveProcessCommunicator(p), send);
        this->setProcessCommunicatorToRecvArry(this->giveProcessCommunicator(p), recv);

        // The models size the buffers for their own exchanges (e.g. LinearStatic for the prescribed values only);
        // the values of the remote dof managers may be those of any primary dof (free unknowns, global equation
        // numbers, reactions), so make room for all of them, one double packed at a time. The buffers are shared and
        // never shrink.
        ProcessCommunicatorBuff *pcb = this->giveProcessCommunicator(p)->giveProcessCommunicatorBuff();
        pcb->resizeSendBuffer( pcb->giveSendBuff().givePackSizeOfDouble(1) * primaryDofs(sendMaps [ p ]) );
        pcb->resizeReceiveBuffer( pcb->giveRecvBuff().givePackSizeOfDouble(1) * primaryDofs(recvMaps [ p ]) );
    }

    initialized = true;
}

int
NodeCommunicator :: setProcessCommunicatorToSendArry(ProcessCommunicator *processComm, IntArray &map)
{
    sortCommMap(map, & ProblemCommunicator :: DofManCmp);
    processComm->setToSendArry(engngModel, map, 0); ///@todo We could call separate functions for node and elements instead of passing an argument
    return 1;
}

int
NodeCommunicator :: setProcessCommunicatorToRecvArry(ProcessCommunicator *processComm, IntArray &map)
{
    sortCommMap(map, & ProblemCommunicator :: DofManCmp);
    processComm->setToRecvArry(engngModel, map, 0);
    return 1;
}

int
ElementCommunicator :: setProcessCommunicatorToSendArry(ProcessCommunicator *processComm, IntArray &map)
{
    sortCommMap(map, & ProblemCommunicator :: ElemCmp);
    processComm->setToSendArry(engngModel, map, 1);
    return 1;
}

int
ElementCommunicator :: setProcessCommunicatorToRecvArry(ProcessCommunicator *processComm, IntArray &map)
{
    sortCommMap(map, & ProblemCommunicator :: ElemCmp);
    processComm->setToRecvArry(engngModel, map, 1);
    return 1;
}


void
ProblemCommunicator :: sortCommMap( IntArray &map, int ( ProblemCommunicator :: *cmp )( int, int ) )
{
    this->quickSortCommMap(map, 1, map.giveSize(), cmp);
}


void
ProblemCommunicator :: quickSortCommMap( IntArray &map, int l, int r, int ( ProblemCommunicator :: *cmp )( int, int ) )
{
    if ( r <= l ) {
        return;
    }

    int i = quickSortPartition(map, l, r, cmp);
    quickSortCommMap(map, l, i - 1, cmp);
    quickSortCommMap(map, i + 1, r, cmp);
}


int
ProblemCommunicator :: quickSortPartition( IntArray &map, int l, int r, int ( ProblemCommunicator :: *cmp )( int, int ) )
{
    int i = l - 1, j = r;
    int v = map.at(r);

    for ( ; ; ) {
        while ( ( ( this->*cmp )(map.at(++i), v) ) < 0 ) {
            ;
        }

        while ( ( ( this->*cmp )( v, map.at(--j) ) ) < 0 ) {
            if ( j == l ) {
                break;
            }
        }

        if ( i >= j ) {
            break;
        }

        std::swap(map.at(i), map.at(j));
    }

    std::swap(map.at(i), map.at(r));
    return i;
}


int
ProblemCommunicator :: DofManCmp(int i, int j)
{
    return ( engngModel->giveDomain(1)->giveDofManager(i)->giveGlobalNumber() -
            engngModel->giveDomain(1)->giveDofManager(j)->giveGlobalNumber() );
}
int
ProblemCommunicator :: ElemCmp(int i, int j)
{
    return ( engngModel->giveDomain(1)->giveElement(i)->giveGlobalNumber() -
            engngModel->giveDomain(1)->giveElement(j)->giveGlobalNumber() );
}
} // end namespace oofem

