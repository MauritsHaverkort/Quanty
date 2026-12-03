#include "BasicMath_BlockAndersonMatrix.cpp"
#include "BasicMath_BlockListOfPoles.cpp"
#include "BasicMath_BlockMatrixToOperator.cpp"
#include "BasicMath_BlockNaturalImpurityOrbital.cpp"
#include "BasicMath_BlockTridiagonalMatrix.cpp"
#include "BasicMath_BlockDoubleTridiagnonalMatrix.cpp"
#include "BasicMath_BlockTypeConversion.cpp"

/* Free the BlockMatrix, independent if the type is capital or small */
/* Block types read from the lua stack need different freeing depending on capital or small cap */
/* use FreeBlockMatrixFromLua instead */
uint32_t FreeBlockMatrix(ResponsefunctionType *M)
{
  if(M->NSuggestedGridPoints!=0)
  {
    free(M->SuggestedGrid);
    M->SuggestedGrid=NULL;
    M->NSuggestedGridPoints=0;
  }
  switch (M->type|32) {
    case 'l':
    {
      FreeBlockListOfPoles((BlockListOfPoles *)M->data);
      free((BlockListOfPoles *)(M->data));
      return 0;
    }
    case 'a':
    {
      FreeBlockAndersonMatrix((BlockAndersonMatrixType *)M->data);
      free((BlockAndersonMatrixType *)(M->data));
      return 0;
    }
    case 't':
    {
      FreeBlockTridiagonalMatrix((BlockTriDiagonalMatrixType *)M->data);
      free((BlockTriDiagonalMatrixType *)(M->data));
      return 0;
    }
    case 'n':
    {
      FreeBlockNaturalImpurityOrbitalMatrix((BlockNaturalImpurityOrbitalMatrixType *)M->data);
      free((BlockNaturalImpurityOrbitalMatrixType *)(M->data));
      return 0;
    }
    case 'd':
    {
      FreeBlockDoubleTriDiagonalMatrix((BlockDoubleTriDiagonalMatrixType *)M->data);
      free((BlockDoubleTriDiagonalMatrixType *)(M->data));
      return 0;
    }
    default:
    {
      printf("Error in FreeBlockMatrix unrecognized type %c\n",M->type);
      return 1;
    }
  }
}

/* capital read from table and needs to be freed, small read from user data type */
uint32_t FreeBlockMatrixFromLua(ResponsefunctionType *M)
{
  if((M->type>='A') && (M->type<='Z') && (M->NSuggestedGridPoints!=0))
  {
    free(M->SuggestedGrid);
    M->SuggestedGrid=NULL;
    M->NSuggestedGridPoints=0;
  }
  switch (M->type) {
    case 'l':
    {
      return 0;
    }
    case 'L':
    {
      FreeBlockListOfPoles((BlockListOfPoles *)M->data);
      free((BlockListOfPoles *)(M->data));
      return 0;
    }
    case 'a':
    {
      return 0;
    }
    case 'A':
    {
      FreeBlockAndersonMatrix((BlockAndersonMatrixType *)M->data);
      free((BlockAndersonMatrixType *)(M->data));
      return 0;
    }
    case 't':
    {
      return 0;
    }
    case 'T':
    {
      FreeBlockTridiagonalMatrix((BlockTriDiagonalMatrixType *)M->data);
      free((BlockTriDiagonalMatrixType *)(M->data));
      return 0;
    }
    case 'n':
    {
      return 0;
    }
    case 'N':
    {
      FreeBlockNaturalImpurityOrbitalMatrix((BlockNaturalImpurityOrbitalMatrixType *)M->data);
      free((BlockNaturalImpurityOrbitalMatrixType *)(M->data));
      return 0;
    }
    case 'd':
    {
      return 0;
    }
    case 'D':
    {
      FreeBlockDoubleTriDiagonalMatrix((BlockDoubleTriDiagonalMatrixType *)M->data);
      free((BlockDoubleTriDiagonalMatrixType *)(M->data));
      return 0;
    }
    default:
    {
      printf("Error in FreeBlockMatrixFromLua unrecognized type %c",M->type);
      return 1;
    }
  }
}

/*
 * change the type of a Block response function from M->type to type
 * SingularValue is used in TriDiagonal Matrices to determine when to deflate the matrix dimension
 * MinimalPoleWeigth is used in ListOfPoles or Anderson Matrices to set weight to zero (can be set to be relative)
 * MinimalPoleDistance is used in ListOfPoles or Anderson Matrices to determine if two poles are merged (can be set to be relative)
 * KbT is used in NaturalImpurity representaiton and DoubleTriDiagonal representation to seperate val and con bath
 */
int ConvertBlockMatrix(const ResponsefunctionType *const Min, ResponsefunctionType *Mout, const char type, const char * const Method, const double T, const double SingularValue, const double MinimalPoleWeigth, const double MinimalPoleDistance, bool deflate, bool relativeDistance, bool relativeWeigth)
{
  return ConvertBlockMatrix(Min, Mout, type, Method, T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance, deflate, relativeDistance, relativeWeigth, NTriMaxNoLimit, NTriMaxNoLimit);
}

/*  NTriMaxVal and NTriMaxCon put a ceiling on the length of the chain(s) the conversion
 *  produces: NTriMaxVal on the one chain of a block tri-diagonal matrix, and the two of
 *  them on the valence and the conduction chain of a block NaturalImpurityOrbital or a
 *  block DoubleTri matrix. A block list of poles and a block Anderson matrix have no chain
 *  and ignore both. See ConvertResponsefunction for where the ceiling is applied.
 */
int ConvertBlockMatrix(const ResponsefunctionType *const Min, ResponsefunctionType *Mout, const char type, const char * const Method, const double T, const double SingularValue, const double MinimalPoleWeigth, const double MinimalPoleDistance, bool deflate, bool relativeDistance, bool relativeWeigth, uint32_t const NTriMaxVal, uint32_t const NTriMaxCon)
{
  if(Min->Block!=true)
  {
    printf("ERROR: called ConvertBlockMatrix on a ResponsefunctionType that is not in Block Form.\n");
    Mout->type=type;
    Mout->data=NULL;
    Mout->Block=true;
    Mout->NSuggestedGridPoints=0;
    Mout->SuggestedGrid=NULL;
    return 1;
  }
  Mout->NSuggestedGridPoints = 0;
  Mout->type = type;
  Mout->Block = true;
  /*  as in ConvertResponsefunction: the switch below leaves data untouched when it does
   *  not recognize the type of Min, and the tail has to be able to see that */
  Mout->data = NULL;
  Mout->NSuggestedGridPoints=Min->NSuggestedGridPoints;
  if(Mout->NSuggestedGridPoints==0)
  {
    Mout->SuggestedGrid=NULL;
  }
  else
  {
    Mout->SuggestedGrid= (double*)malloc(Mout->NSuggestedGridPoints*sizeof(double));
    memcpy(Mout->SuggestedGrid, Min->SuggestedGrid, Mout->NSuggestedGridPoints*sizeof(double));
  }
  switch (Min->type|32)      // original type
  {
    case 'l': // original list of poles
    {
      /*  Method "RKPW" takes the chain of the poles from BlockListOfPolesToBlockTridiagonalMatrixRKPW,
       *  any other the block Lanczos  */
      bool const RKPW = (Method != NULL) && (strcmp(Method, "RKPW") == 0);
      switch (type|32)     // target type
      {
        case 'l':
        {
          Mout->data = (void*) malloc(sizeof(BlockListOfPoles));
          CopyBlockListOfPoles(*(BlockListOfPoles*)Min->data, (BlockListOfPoles*)Mout->data);
        }
        break;
        case 't':
        {
          Mout->data = (void*) malloc(sizeof(BlockTriDiagonalMatrixType));
          BlockListOfPolesToBlockTridiagonalMatrix(*(BlockListOfPoles*)Min->data, (BlockTriDiagonalMatrixType*)Mout->data, ((BlockListOfPoles*)(Min->data))->N, SingularValue, NTriMaxVal, RKPW);
        }
        break;
        case 'a':
        {
          Mout->data = (void*) malloc(sizeof(BlockAndersonMatrixType));
          BlockListOfPolesToBlockAndersonMatrix(*(BlockListOfPoles*)Min->data, (BlockAndersonMatrixType*)Mout->data,  ((BlockListOfPoles*)(Min->data))->N+1, SingularValue, RKPW);
        }
        break;
        case 'n':
        {
          Mout->data = (void*) malloc(sizeof(BlockNaturalImpurityOrbitalMatrixType));
          BlockListOfPolesToBlockNaturalImpurityOrbitalMatrix((BlockListOfPoles*)(Min->data), (BlockNaturalImpurityOrbitalMatrixType*)(Mout->data), T, SingularValue, ((BlockListOfPoles*)(Min->data))->N+1, ((BlockListOfPoles*)(Min->data))->N+1, NTriMaxVal, NTriMaxCon, RKPW);
        }
        break;
        case 'd':
        {
          Mout->data = (void*) malloc(sizeof(BlockDoubleTriDiagonalMatrixType));
          /* a negative MinimalPoleDistance asks for the standard value, which
             BlockListOfPolesMergeDegeneratePoles decides */
          if(BlockListOfPolesToBlockDoubleTriDiagonalMatrix((BlockListOfPoles*)(Min->data), (BlockDoubleTriDiagonalMatrixType*)Mout->data, T, SingularValue, MinimalPoleDistance, RKPW))
          {
            printf("BlockListOfPolesToBlockDoubleTriDiagonalMatrix failed in ConvertBlockMatrix\n");
            free(Mout->data);
            Mout->data = NULL;
            return 1;
          }
        }
        break;
        default:
        {
          printf("Error in ConvertBlockMatrix unrecognized type to convert to: %c", type);
        }
        break;
      }
    }
    break;
    case 't': // original tri-diagonal
    {
      switch (type|32)
      {
        case 'l':
        {
          Mout->data = (void*) malloc(sizeof(BlockListOfPoles));
          if(Min->NSuggestedGridPoints!=0)
          {
            BlockTriDiagonalMatrixToBlockListOfPolesVariableGrid((BlockTriDiagonalMatrixType*)Min->data, (BlockListOfPoles*)Mout->data, Min->SuggestedGrid, Min->NSuggestedGridPoints);
          }
          else if((Method != NULL) && (strcmp(Method, "Band") == 0))
          {
            /*  the poles from the band matrix of the chain, without its dense eigensystem  */
            if(BlockTriDiagonalMatrixToBlockListOfPolesBand((BlockTriDiagonalMatrixType*)Min->data, (BlockListOfPoles*)Mout->data, MinimalPoleDistance, relativeDistance))
            {
              printf("BlockTriDiagonalMatrixToBlockListOfPolesBand failed in ConvertBlockMatrix\n");
              free(Mout->data);
              Mout->data = NULL;
              return 1;
            }
          }
          else if((Method != NULL) && (strcmp(Method, "Dense") == 0))
          {
            BlockTriDiagonalMatrixToBlockListOfPolesDense((BlockTriDiagonalMatrixType*)Min->data, (BlockListOfPoles*)Mout->data, MinimalPoleDistance, relativeDistance);
          }
          else
          {
            BlockTriDiagonalMatrixToBlockListOfPoles((BlockTriDiagonalMatrixType*)Min->data, (BlockListOfPoles*)Mout->data, MinimalPoleDistance, relativeDistance);
          }
        }
        break;
        case 't':
        {
          Mout->data = (void*) malloc(sizeof(BlockTriDiagonalMatrixType));
          CopyBlockTridiagonalMatrix(*(BlockTriDiagonalMatrixType*)Min->data, (BlockTriDiagonalMatrixType*)Mout->data);
        }
        break;
        case 'a':
        {
          Mout->data = (void*) malloc(sizeof(BlockAndersonMatrixType));
          BlockTriDiagonalMatrixToBlockAndersonMatrix(*(BlockTriDiagonalMatrixType*)Min->data, (BlockAndersonMatrixType*)Mout->data);
        }
        break;
        case 'n':
        {
          Mout->data = (void*) malloc(sizeof(BlockNaturalImpurityOrbitalMatrixType));
          BlockTriDiagonalMatrixToBlockNaturalImpurityMatrix(*(BlockTriDiagonalMatrixType*)Min->data,(BlockNaturalImpurityOrbitalMatrixType*)Mout->data,T, SingularValue, MinimalPoleDistance, relativeDistance);
        }
        break;
        case 'd':
        {
          Mout->data = (void*) malloc(sizeof(BlockDoubleTriDiagonalMatrixType));
          /* a negative MinimalPoleDistance asks for the standard value, which
             BlockListOfPolesMergeDegeneratePoles decides */
          if(BlockTriDiagonalMatrixToBlockDoubleTriDiagonalMatrix(*(BlockTriDiagonalMatrixType*)Min->data,(BlockDoubleTriDiagonalMatrixType*)Mout->data,T,SingularValue,MinimalPoleDistance))
          {
            printf("BlockTriDiagonalMatrixToBlockDoubleTriDiagonalMatrix failed in ConvertBlockMatrix\n");
            free(Mout->data);
            Mout->data = NULL;
            return 1;
          }
        }
        break;
        default:
        {
          printf("Error in ConvertBlockMatrix unrecognized type to convert to: %c",type);
        }
        break;
      }
    }
    break;
    case 'a': // original anderson matrix
    {
      switch (type|32)
      {
        case 'l':
        {
          Mout->data = (void*) malloc(sizeof(BlockListOfPoles));
          if(Min->NSuggestedGridPoints!=0)
          {
            BlockAndersonMatrixToBlockListOfPolesVariableGrid(*(BlockAndersonMatrixType*)Min->data, (BlockListOfPoles*)Mout->data, Min->SuggestedGrid, Min->NSuggestedGridPoints);
          }
          else
          {
            BlockAndersonMatrixToBlockListOfPoles((BlockAndersonMatrixType*)Min->data, (BlockListOfPoles*)Mout->data, MinimalPoleDistance, relativeDistance);
          }
        }
        break;
        case 't':
        {
          Mout->data = (void*) malloc(sizeof(BlockTriDiagonalMatrixType));
          BlockAndersonMatrixToBlockTridiagonalMatrix((BlockAndersonMatrixType*)Min->data, (BlockTriDiagonalMatrixType*)Mout->data, SingularValue, MinimalPoleDistance, relativeDistance);
        }
        break;
        case 'a':
        {
          Mout->data = (void*) malloc(sizeof(BlockAndersonMatrixType));
          CopyBlockAndersonMatrix(*(BlockAndersonMatrixType*)Min->data, (BlockAndersonMatrixType*)Mout->data);
        }
        break;
        case 'n':
        {
          Mout->data = (void*) malloc(sizeof(BlockNaturalImpurityOrbitalMatrixType));
          BlockAndersonMatrixToBlockNaturalImpurityOrbitalMatrix((BlockAndersonMatrixType*)Min->data,(BlockNaturalImpurityOrbitalMatrixType*)Mout->data,T, SingularValue, MinimalPoleDistance, relativeDistance);
        }
        break;
        case 'd':
        {
          Mout->data = (void*) malloc(sizeof(BlockDoubleTriDiagonalMatrixType));
          /* a negative MinimalPoleDistance asks for the standard value, which
             BlockListOfPolesMergeDegeneratePoles decides */
          if(BlockAndersonMatrixToBlockDoubleTriDiagonalMatrix((BlockAndersonMatrixType*)Min->data,(BlockDoubleTriDiagonalMatrixType*)Mout->data,T,SingularValue,MinimalPoleDistance))
          {
            printf("BlockAndersonMatrixToBlockDoubleTriDiagonalMatrix failed in ConvertBlockMatrix\n");
            free(Mout->data);
            Mout->data = NULL;
            return 1;
          }
        }
        break;
        default:
        {
          printf("Error in ConvertBlockMatrix unrecognized type: %c",type);
          return 1;
        }
        break;
      }
    }
    break;
    case 'n': // original natural impurity orbitals
    {
      switch (type|32)
      {
        case 'l':
        {
          Mout->data = (void*) malloc(sizeof(BlockListOfPoles));
          if(Min->NSuggestedGridPoints!=0)
          {
            BlockNaturalImpurityOrbitalMatrixToBlockListOfPolesVariableGrid(*(BlockNaturalImpurityOrbitalMatrixType*)Min->data, (BlockListOfPoles*)Mout->data, Min->SuggestedGrid, Min->NSuggestedGridPoints);
          }
          else
          {
            BlockNaturalImpurityOrbitalMatrixToBlockListOfPoles((BlockNaturalImpurityOrbitalMatrixType*)Min->data, (BlockListOfPoles*)Mout->data, MinimalPoleDistance, relativeDistance);
          }
        }
        break;
        case 't':
        {
          Mout->data = (void*) malloc(sizeof(BlockTriDiagonalMatrixType));
          BlockNaturalImpurityOrbitalMatrixToBlockTridiagonalMatrix((BlockNaturalImpurityOrbitalMatrixType*)Min->data, (BlockTriDiagonalMatrixType*)Mout->data, SingularValue);
        }
        break;
        case 'a':
        {
          Mout->data = (void*) malloc(sizeof(BlockAndersonMatrixType));
          BlockNaturalImpurityOrbitalMatrixToBlockAndersonMatrix((BlockNaturalImpurityOrbitalMatrixType*)Min->data, (BlockAndersonMatrixType*)Mout->data);

        }
        break;
        case 'n':
        {
          Mout->data = (void*) malloc(sizeof(BlockNaturalImpurityOrbitalMatrixType));
          CopyBlockNaturalImpurityOrbitalMatrix(*(BlockNaturalImpurityOrbitalMatrixType*)Min->data, (BlockNaturalImpurityOrbitalMatrixType*)Mout->data);
        }
        break;
        case 'd':
        {
          Mout->data = (void*) malloc(sizeof(BlockDoubleTriDiagonalMatrixType));
          /* a negative MinimalPoleDistance asks for the standard value, which
             BlockListOfPolesMergeDegeneratePoles decides */
          if(BlockNaturalImpurityOrbitalMatrixToBlockDoubleTridiagonalMatrix((BlockNaturalImpurityOrbitalMatrixType*)Min->data, (BlockDoubleTriDiagonalMatrixType*)Mout->data, T, SingularValue, MinimalPoleDistance))
          {
            printf("BlockNaturalImpurityOrbitalMatrixToBlockDoubleTridiagonalMatrix failed in ConvertBlockMatrix\n");
            free(Mout->data);
            Mout->data = NULL;
            return 1;
          }
        }
        break;
        default:
        {
          printf("Error in ConvertBlockMatrix unrecognized type to convert to: %c",type);
        }
        break;
      }
    }
    break;
    case 'd': // original double tri-diagonal
    {
      switch (type|32)
      {
        case 'n':
        {
          Mout->data = (void*) malloc(sizeof(BlockNaturalImpurityOrbitalMatrixType));
          /* through the list of poles: kBT for the Fermi split, SingularValue for the
             deflation of the two block Lanczos runs, MinimalPoleDistance for the merge */
          if(BlockDoubleTriDiagonalMatrixToBlockNaturalImpurityMatrix((BlockDoubleTriDiagonalMatrixType*)Min->data,(BlockNaturalImpurityOrbitalMatrixType*)Mout->data,T,SingularValue,MinimalPoleDistance,relativeDistance))
          {
            printf("BlockDoubleTriDiagonalMatrixToBlockNaturalImpurityMatrix failed in ConvertBlockMatrix\n");
            free(Mout->data);
            Mout->data = NULL;
            return 1;
          }
        }
        break;
        case 'l':
        {
          Mout->data = (void*) malloc(sizeof(BlockListOfPoles));
          /* a negative MinimalPoleDistance asks for the standard value, which
             BlockListOfPolesMergeDegeneratePoles decides */
          if(BlockDoubleTriDiagonalMatrixToBlockListOfPoles((BlockDoubleTriDiagonalMatrixType*)Min->data,(BlockListOfPoles*)Mout->data,MinimalPoleDistance,relativeDistance))
          {
            printf("BlockDoubleTriDiagonalMatrixToBlockListOfPoles failed in ConvertBlockMatrix\n");
            free(Mout->data);
            Mout->data = NULL;
            return 1;
          }
        }
        break;
        case 't':
        {
          Mout->data = (void*) malloc(sizeof(BlockTriDiagonalMatrixType));
          /* through the Anderson form: SingularValue is what the block Lanczos of the
             second step deflates on, MinimalPoleDistance the merge tolerance of the
             first, negative asking for the standard value */
          if(BlockDoubleTriDiagonalMatrixToBlockTriDiagonalMatrix((BlockDoubleTriDiagonalMatrixType*)Min->data,(BlockTriDiagonalMatrixType*)Mout->data,SingularValue,MinimalPoleDistance,relativeDistance))
          {
            printf("BlockDoubleTriDiagonalMatrixToBlockTriDiagonalMatrix failed in ConvertBlockMatrix\n");
            free(Mout->data);
            Mout->data = NULL;
            return 1;
          }
        }
        break;
        case 'a':
        {
          Mout->data = (void*) malloc(sizeof(BlockAndersonMatrixType));
          /* a negative MinimalPoleDistance asks for the standard value, which
             BlockListOfPolesMergeDegeneratePoles decides */
          if(BlockDoubleTriDiagonalMatrixToBlockAndersonMatrix((BlockDoubleTriDiagonalMatrixType*)Min->data,(BlockAndersonMatrixType*)Mout->data,MinimalPoleDistance,relativeDistance))
          {
            printf("BlockDoubleTriDiagonalMatrixToBlockAndersonMatrix failed in ConvertBlockMatrix\n");
            free(Mout->data);
            Mout->data = NULL;
            return 1;
          }
        }
        break;
        case 'd':
        {
          Mout->data = (void*) malloc(sizeof(BlockDoubleTriDiagonalMatrixType));
          CopyBlockDoubleTriDiagonalMatrix(*(BlockDoubleTriDiagonalMatrixType*)Min->data, (BlockDoubleTriDiagonalMatrixType*)Mout->data);
        }
        break;
        default:
        {
          //TODO: conversions from BlockDoubleTriDiagonalMatrixType to other types
          printf("Error in ConvertBlockMatrix conversion from DoubleTri to %c is not implemented\n",type);
          Mout->data = NULL;
          return 1;
        }
        break;
      }
    }
    break;
    default:
    {
      printf("Error in ConvertBlockMatrix unrecognized type of M: %c",Min->type);
    }
    break;
  }
  if(Mout->data==NULL) return 0;
  return ResponsefunctionTruncate(Mout, NTriMaxVal, NTriMaxCon);
}

/*  Rotate the block representation of a response function, GRot = U^* G U^T.
 *
 *  Currently all response functions are transformed to a (Block) list of poles format. This takes the option MinimalPoleDistance.
 */
int BlockResponseFunctionRotate(const ResponsefunctionType *const G, const CompactMatrixType *const U, ResponsefunctionType * const GRot, double const T, double const SingularValue, double const MinimalPoleWeigth, const double MinimalPoleDistance)
{
  GRot->type  = G->type;
  GRot->Block = G->Block;
  GRot->NSuggestedGridPoints = G->NSuggestedGridPoints;
  if(GRot->NSuggestedGridPoints==0)
  {
    GRot->SuggestedGrid=NULL;
  }
  else
  {
    GRot->SuggestedGrid= (double*)malloc(GRot->NSuggestedGridPoints*sizeof(double));
    memcpy(GRot->SuggestedGrid, G->SuggestedGrid, GRot->NSuggestedGridPoints*sizeof(double));
  }
  switch (G->type|32)      // original type
  {
    case 'l': // original list of poles
    {
      char Name[MAXStrLength];
      BlockListOfPoles *GRotData, *GData;
      CompactMatrixType Gi, GRoti;
      GData = ((BlockListOfPoles*)(G->data));
      GRotData = (BlockListOfPoles*)malloc(sizeof(BlockListOfPoles));
      GRot->data = GRotData;
      GRotData->BlockSize = U->Ni;
      GRotData->QComplex = GData->QComplex;
      if(U->QComplex!=0) GRotData->QComplex = 1;
      GRotData->N = GData->N;
      InitBlockListOfPoles(GRotData);
      strcpy(GRotData->Name, GData->Name);
      GRotData->mu = GData->mu;
      Gi.QComplex = GData->QComplex;
      Gi.Ni = GData->BlockSize;
      Gi.Nj = GData->BlockSize;
      Gi.Name = Name;
      GRoti.QComplex = GRotData->QComplex;
      GRoti.Ni = GRotData->BlockSize;
      GRoti.Nj = GRotData->BlockSize;
      GRoti.Name = Name;
      // Rotate a0
      if(Gi.QComplex==0)
      {
        Gi.VRe = GData->a0Re;
      }
      else
      {
        Gi.V = GData->a0;
      }
      if(GRoti.QComplex==0)
      {
        GRoti.VRe = GRotData->a0Re;
      }
      else
      {
        GRoti.V = GRotData->a0;
      }
      CompactMatrixMultiply3PreAllocated('*', 'N', 'T', U, &Gi, U, &GRoti);
      // Rotate the residus of the poles
      for(int i=0; i<GData->N; i++)
      {
        if(Gi.QComplex==0)
        {
          Gi.VRe = &(GData->VRe[i*(Sqr(GData->BlockSize)+1)+1]);
        }
        else
        {
          Gi.V = &(GData->V[i*(Sqr(GData->BlockSize)+1)+1]);
          GRotData->V[i*(Sqr(GRotData->BlockSize)+1)]=GData->V[i*(Sqr(GData->BlockSize)+1)];
        }
        if(GRoti.QComplex==0)
        {
          GRoti.VRe = &(GRotData->VRe[i*(Sqr(GRotData->BlockSize)+1)+1]);
          GRotData->VRe[i*(Sqr(GRotData->BlockSize)+1)]=GData->VRe[i*(Sqr(GData->BlockSize)+1)];
        }
        else
        {
          GRoti.V = &(GRotData->V[i*(Sqr(GRotData->BlockSize)+1)+1]);
          if(Gi.QComplex==0)
          {
            GRotData->V[i*(Sqr(GRotData->BlockSize)+1)].Re=GData->VRe[i*(Sqr(GData->BlockSize)+1)];
            GRotData->V[i*(Sqr(GRotData->BlockSize)+1)].Im=0;
          }
        }
        CompactMatrixMultiply3PreAllocated('*', 'N', 'T', U, &Gi, U, &GRoti);
      }
    }
    break;
    case 't': // original tri-diagonal
    {
      ResponsefunctionType Gp;
      ConvertBlockMatrix(G, &Gp, 'L', "Default", T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance, false, false, false);
      BlockResponseFunctionRotate(&Gp, U, GRot, T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance);
      FreeResponsefunction(&Gp);
      return 0;
    }
    break;
    case 'a': // original anderson matrix
    {
      ResponsefunctionType Gp;
      ConvertBlockMatrix(G, &Gp, 'L', "Default", T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance, false, false, false);
      BlockResponseFunctionRotate(&Gp, U, GRot, T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance);
      FreeResponsefunction(&Gp);
      return 0;
    }
    break;
    case 'n': // original natural impurity orbitals
    {
      ResponsefunctionType Gp;
      ConvertBlockMatrix(G, &Gp, 'L', "Default", T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance, false, false, false);
      BlockResponseFunctionRotate(&Gp, U, GRot, T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance);
      FreeResponsefunction(&Gp);
      return 0;
    }
    break;
    case 'd': // original double tri-diagonal
    {
      ResponsefunctionType Gp;
      if(ConvertBlockMatrix(G, &Gp, 'L', "Default", T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance, false, false, false))
      {
        printf("ConvertBlockMatrix to a list of poles failed in BlockResponseFunctionRotate\n");
        fflush(stdout);
        return 1;
      }
      if(BlockResponseFunctionRotate(&Gp, U, GRot, T, SingularValue, MinimalPoleWeigth, MinimalPoleDistance))
      {
        printf("BlockResponseFunctionRotate failed on the list of poles in BlockResponseFunctionRotate\n");
        fflush(stdout);
        FreeResponsefunction(&Gp);
        return 1;
      }
      FreeResponsefunction(&Gp);
      return 0;
    }
    break;
    default:
    {
      /*  return 1 rather than falling through to the return 0 below: the caller has to be
       *  told, or it hands lua a response function whose data was never allocated and the
       *  first use of it takes the process down */
      printf("Error in BlockResponseFunctionRotate unrecognized type of G: %c\n",G->type);
      fflush(stdout);
      return 1;
    }
    break;
  }
  return 0;
}

