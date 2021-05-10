#include "smith_waterman_parallel.h"
//#include <algorithm>
#include "utils.h"
#include <stdio.h>

using namespace Algorithms;

SmithWatermanParallel::SmithWatermanParallel(int seq1Length, int seq2Length, char* seq1, char* seq2, int gapOp, int gapEx):SimilarityAlgorithmParallel(seq1Length, seq2Length), gapOp(gapOp), gapEx(gapEx)
{
  A = new int*[seq1Length + 1];
  E = new int*[seq1Length + 1]; //left matrix
  F = new int*[seq1Length + 1]; //up matrix
  B = new BackUpStruct*[seq1Length + 1];

  A[0] = new int[(seq1Length + 1) * (seq2Length + 1)];
  E[0] = new int[(seq1Length + 1) * (seq2Length + 1)];
  F[0] = new int[(seq1Length + 1) * (seq2Length + 1)];
  B[0] = new BackUpStruct[(seq1Length + 1) * (seq2Length + 1)];

  for (int i = 1; i < seq1Length + 1; i++)
  {
    A[i] = A[0] + (seq2Length + 1)*i;
    E[i] = E[0] + (seq2Length + 1)*i;
    F[i] = F[0] + (seq2Length + 1)*i;
    B[i] = B[0] + (seq2Length + 1)*i;
  }

  setSeq1(seq1, seq1Length);
  setSeq2(seq2, seq2Length);
}

int SmithWatermanParallel::matchMissmatchScore(char a, char b) {
  if (a == b)
    return matchScore;
  else
    return missmatchScore;
}  /* End of matchMissmatchScore */



void SmithWatermanParallel::FillCell(int i, int j)
{

      //printf("at %d, %d = %c %c\n", i, j, seq1[i-1], seq2[j-1]);
      E[i][j] = MAX(E[i][j - 1] - gapEx, A[i][j - 1] - gapOp);
      B[i][j - 1].continueLeft = (E[i][j] == E[i][j - 1] - gapEx);
      F[i][j] = MAX(F[i - 1][j] - gapEx, A[i - 1][j] - gapOp);
      B[i - 1][j].continueUp = (F[i][j] == F[i - 1][j] - gapEx);

      A[i][j] = MAX3(E[i][j], F[i][j], A[i - 1][j - 1] + matchMissmatchScore(seq1[i-1], seq2[j-1]));
      A[i][j] = MAX(A[i][j], 0);


      if (A[i][j] == 0)
        B[i][j].backDirection = stop; //SPECYFIC FOR SMITH WATERMAN
      else if(A[i][j] == (A[i - 1][j - 1] + matchMissmatchScore(seq1[i-1], seq2[j-1])))
        B[i][j].backDirection = crosswise;
      else if(A[i][j] == E[i][j])
        B[i][j].backDirection = left;
      else //if(A[i][j] == F[i][j])
        B[i][j].backDirection = up;


      if(A[i][j] > maxVal)
      {
        maxX = j;
        maxY = i;
        maxVal = A[i][j];
      }

    }


void SmithWatermanParallel::FillMatrices() {
  /*
   *   s e q 2
   * s
   * e
   * q
   * 1
   */
  //E - responsible for left direction
  //F - responsible for up   direction

  maxVal = INT_MIN;
  int num_diagonal = seq1Length + seq2Length - 1;
  int num_elements, min_length, max_length;
  int k = 0;
  int g = 0;
  int seq1bigger = 0;
  
  if (seq1Length > seq2Length) {
    min_length = seq2Length;
    max_length = seq1Length;
    seq1bigger = 1;
  } else {
    min_length = seq1Length;
    max_length = seq2Length;
  }


  for (int i = 1; i < num_diagonal + 1; i++) {
    if (i <= min_length) {
      num_elements = i;
    } else if (i <= max_length) {
      k += 1;
      num_elements = min_length;
    } else {
      g += 1;
      num_elements = min_length - g;
    }

    #pragma omp parallel for
    for (int j = 1; j < num_elements + 1; j++) {
      FillCell(diag_to_rows(i, j, k, seq1Length, g, seq1bigger), diag_to_columns(j, k, g, seq1bigger));
    }
  }

  printf("maxY %d maxX %d maxVal %d\n", maxY, maxX, maxVal);
}


int SmithWatermanParallel::diag_to_rows(int diag_num, int element_num, int k, int row_max, int g, int is_seq1bigger) {
  if (is_seq1bigger) {
    if (g > 0) {
      return row_max - (element_num - 1);
    } else {
      return diag_num - (element_num - 1);  
    }
  
  } else {
    if (k > 0 || g > 0) {
      return row_max - (element_num - 1);
    } else {
      return diag_num - (element_num - 1);  
    }
  }
}

int SmithWatermanParallel::diag_to_columns(int element_num, int k, int g, int is_seq1bigger) {
  if (is_seq1bigger) {
    return element_num + g;
  } else {
    return element_num + k + g;  
  }
}

void SmithWatermanParallel::BackwardMoving() {
  //BACKWARD MOVING
  int carret = 0;

  int y = maxY; // row
  int x = maxX; // column

  BackDirection prev = crosswise;
  while(B[y][x].backDirection != stop) {

    path.push_back(std::make_pair(y, x));
    if (prev == up && B[y][x].continueUp)      //CONTINUE GOING UP
    {                                          //GAP EXTENSION
      carret++;
      y--;
    }
    
    else if (prev == left && B[y][x].continueLeft) //CONTINUE GOING LEFT
    {                                         //GAP EXTENSION
      carret++;
      x--;
    }
    
    else
    {
      prev = B[y][x].backDirection;
      if(prev == up)
      {
        carret++;
        y--;
      }
      else if(prev == left)
      {
        carret++;
        x--;
      }
      else //prev == crosswise
      {
        carret++;
        x--;
        y--;
      }
    }
  }
}
