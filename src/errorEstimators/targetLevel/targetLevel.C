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

\*---------------------------------------------------------------------------*/

#include "targetLevel.H"
#include "addToRunTimeSelectionTable.H"
#include "labelIOList.H"

#include <cmath>

namespace Foam
{
namespace errorEstimators
{
    defineTypeNameAndDebug(targetLevel, 0);
    addToRunTimeSelectionTable(errorEstimator, targetLevel, dictionary);
}
}


Foam::errorEstimators::targetLevel::targetLevel
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& name
)
:
    errorEstimator(mesh, dict, name),
    fieldName_("targetRefinementLevel"),
    levelTolerance_(1e-9),
    targetLevel_()
{
    read(dict);
}


Foam::errorEstimators::targetLevel::~targetLevel()
{}


void Foam::errorEstimators::targetLevel::read(const dictionary& dict)
{
    dict_ = dict;
    fieldName_ = dict.lookupOrDefault<word>
    (
        "fieldName",
        "targetRefinementLevel"
    );
    levelTolerance_ = dict.lookupOrDefault<scalar>("levelTolerance", 1e-9);

    if (!dict.found("maxRefinement"))
    {
        FatalIOErrorInFunction(dict)
            << "targetLevel requires maxRefinement"
            << exit(FatalIOError);
    }

    maxLevel_ = readLabel(dict.lookup("maxRefinement"));
    minDx_ = -1;

    if (maxLevel_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "maxRefinement must be non-negative, found " << maxLevel_
            << exit(FatalIOError);
    }

    if (levelTolerance_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "levelTolerance must be non-negative, found "
            << levelTolerance_
            << exit(FatalIOError);
    }
}


void Foam::errorEstimators::targetLevel::update(const bool)
{
    if (updateCurTimeIndex(false))
    {
        return;
    }

    if (!mesh_.foundObject<volScalarField>(fieldName_))
    {
        FatalErrorInFunction
            << "Cannot find target refinement field '" << fieldName_ << "'" << nl
            << "Available volScalarFields: "
            << mesh_.sortedNames<volScalarField>()
            << exit(FatalError);
    }

    if (!mesh_.foundObject<labelIOList>("cellLevel"))
    {
        FatalErrorInFunction
            << "Cannot find the mesh cellLevel list required by targetLevel"
            << exit(FatalError);
    }

    const volScalarField& levelField
    (
        mesh_.lookupObject<volScalarField>(fieldName_)
    );
    const labelIOList& cellLevel
    (
        mesh_.lookupObject<labelIOList>("cellLevel")
    );

    if (levelField.dimensions() != dimless)
    {
        FatalErrorInFunction
            << "Target refinement field '" << fieldName_
            << "' must be dimensionless, found " << levelField.dimensions()
            << exit(FatalError);
    }

    if
    (
        levelField.size() != mesh_.nCells()
     || cellLevel.size() != mesh_.nCells()
    )
    {
        FatalErrorInFunction
            << "Inconsistent target/cell-level sizes" << nl
            << "mesh cells: " << mesh_.nCells() << nl
            << fieldName_ << ": " << levelField.size() << nl
            << "cellLevel: " << cellLevel.size()
            << exit(FatalError);
    }

    targetLevel_.setSize(mesh_.nCells());

    forAll(targetLevel_, celli)
    {
        const scalar requested = levelField[celli];

        if (!std::isfinite(requested))
        {
            FatalErrorInFunction
                << "Non-finite target refinement level in cell " << celli
                << ": " << requested
                << exit(FatalError);
        }

        const scalar nearest = std::round(requested);
        if (mag(requested - nearest) > levelTolerance_)
        {
            FatalErrorInFunction
                << "Target refinement levels must be integers" << nl
                << "Field '" << fieldName_ << "' has value " << requested
                << " in cell " << celli << nl
                << "Nearest integer: " << nearest << nl
                << "levelTolerance: " << levelTolerance_
                << exit(FatalError);
        }

        if (nearest < 0 || nearest > maxLevel_)
        {
            FatalErrorInFunction
                << "Target refinement level out of range in cell " << celli
                << ": " << nearest << nl
                << "Valid range is [0, " << maxLevel_ << ']'
                << exit(FatalError);
        }

        const label requestedLevel = label(nearest);
        targetLevel_[celli] = requestedLevel;

        if (requestedLevel > cellLevel[celli])
        {
            error_[celli] = 1.0;
        }
        else if (requestedLevel < cellLevel[celli])
        {
            error_[celli] = -1.0;
        }
        else
        {
            error_[celli] = 0.0;
        }
    }
}


Foam::labelList Foam::errorEstimators::targetLevel::maxRefinement() const
{
    if (targetLevel_.size() != mesh_.nCells())
    {
        FatalErrorInFunction
            << "targetLevel::update() must be called before maxRefinement()"
            << exit(FatalError);
    }

    return targetLevel_;
}

// ************************************************************************* //
