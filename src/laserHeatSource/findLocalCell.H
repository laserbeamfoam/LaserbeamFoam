/*---------------------------------------------------------------------------*\
Function
    findLocalCell

Description
    Function to find the cell containing a point. A seed cell is checked first;
    if the point is not in it, the octree of the mesh is searched.

Author
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifndef findLocalCell_H
#define findLocalCell_H

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

    // Find the cell on this processor containing the given point and return its
    // index, or -1 if there is none. The provided seed cell is checked first,
    // as consecutive points are often in the same cell, and then the octree of
    // the mesh is searched.
    // A walk over the neighbours of the seed cell is not used before the
    // octree: for a point on another processor, it would check all the cells
    // of the walk in vain, and this is the case for most of the points close to
    // a processor boundary.
    label findLocalCell
    (
        const point& p,
        const label seedCellID,
        const polyMesh& mesh,
        const Switch debug = false
    )
    {
        // If the seed is out-of-range then search the octree
        if (seedCellID < 0 || seedCellID >= mesh.nCells())
        {
            const label cellID = mesh.findCell(p);
            if (debug)
            {
                Pout<< "    Seed cell out of range: use octree search. "
                    << "Seed ID = " << seedCellID
                    << ", Cell ID = " << cellID << endl;
            }
            return cellID;
        }

        // Trivial case: check if the point is in the seed cell
        // The default pointInCell decomposes the cell into tets; this is more
        // robust on general polyhedral meshes but is expensive. As we almost
        // exclusively use structured grids, we will use the primitiveMesh
        // implementation based on the face planes, which is similar to
        // polyMesh::cellDecomposition::FACE_PLANES
        // if (mesh.pointInCell(p, seedCellID))
        // if
        // (
        //     mesh.pointInCell
        //     (
        //         p, seedCellID, polyMesh::cellDecomposition::FACE_PLANES
        //     )
        // )
        if (mesh.primitiveMesh::pointInCell(p, seedCellID))
        {
            if (debug)
            {
                Pout<< "    Found point in seed cell. Seed ID = " << seedCellID
                    << ", Cell ID = " << seedCellID
                    << endl;
            }
            return seedCellID;
        }

        // Octree search
        const label cellID = mesh.findCell(p);
        if (debug)
        {
            Pout<< "    Octree search. Seed ID = " << seedCellID
                << ", Cell ID = " << cellID << endl;
        }
        return cellID;
    }

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
