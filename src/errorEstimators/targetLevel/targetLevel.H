/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of blastAMR and is distributed under the GNU General
    Public License, version 3 or later.

Class
    Foam::errorEstimators::targetLevel

Description
    Drives each cell toward an explicitly requested refinement level.

    The requested levels are read from a dimensionless volScalarField so the
    field is automatically mapped by the dynamic mesh. Values are checked to
    be finite, non-negative integers within levelTolerance and no larger than
    maxRefinement before they are converted to labels.

SourceFiles
    targetLevel.C

\*---------------------------------------------------------------------------*/

#ifndef targetLevel_H
#define targetLevel_H

#include "errorEstimator.H"

namespace Foam
{
namespace errorEstimators
{

class targetLevel
:
    public errorEstimator
{
    //- Field containing the requested final cell level
    word fieldName_;

    //- Allowed difference between a field value and its nearest integer
    scalar levelTolerance_;

    //- Validated requested levels from the most recent update
    labelList targetLevel_;

public:

    TypeName("targetLevel");

    targetLevel
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const word& name
    );

    virtual ~targetLevel();

    //- Compare requested levels with the mesh cell levels
    virtual void update(const bool scale = true);

    //- Return the validated per-cell requested levels
    virtual labelList maxRefinement() const;

    //- Read configuration without field-value threshold scaffolding
    virtual void read(const dictionary& dict);
};

} // End namespace errorEstimators
} // End namespace Foam

#endif

// ************************************************************************* //
