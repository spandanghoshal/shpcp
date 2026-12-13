// shpcp: Change-Point Detection with the Shortest Hamiltonian Path
// Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh.
// All rights reserved. Use is subject to the academic use licence in the file LICENSE;
// copying, redistribution or modification requires the authors' written permission.

// ---------------------------------------------------------------------------
// kashp.cpp  --  Kruskal-type shortest Hamiltonian path (admissible path of the paper)
//
// Taken without change from the HDCPA package (file src/RcppSource.cpp) by its author,
// Angshuman Roy, a co-author and copyright holder of shpcp, and included here under the
// shpcp licence (see LICENSE) with his permission.
//
// KASHP1 : one Kruskal pass over the pairs sorted by distance; a pair is kept unless it
//          would close a loop or give a vertex a third neighbour. Returns the kept pair
//          indices and the two end points of the path.
// KASHP2 : walks the path and returns the vertex ordering.
// ---------------------------------------------------------------------------
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List KASHP1(IntegerVector V1, IntegerVector V2,int n){
  IntegerVector vsign(n);
  int N=n/2;
  IntegerVector P1(N);
  IntegerVector P2(N);
  IntegerVector ind={1};
  int i=0; //index counter
  int e=0; //edge counter
  int m=0; //marker counter
  while(e<n-1){
    int v1=V1[i];
    int v2=V2[i];
    int xv1=v1-1;
    int xv2=v2-1;
    int s1=vsign[xv1];
    int s2=vsign[xv2];
    int xs1=s1-1;
    int xs2=s2-1;
    if(s1==0 && s2==0){
      P1[m]=v1;
      P2[m]=v2;
      m=m+1;
      vsign[xv1]=m;
      vsign[xv2]=m;
      e=e+1;
      if(i>0)
        ind.push_back(i+1);
    }else if(s1>0 && s2==0){
      vsign[xv1]=-1;
      vsign[xv2]=s1;
      if(P1[xs1]==v1){
        P1[xs1]=v2;
      }else{
        P2[xs1]=v2;
      }
      e=e+1;
      ind.push_back(i+1);
    }else if(s1==0 && s2>0){
      vsign[xv1]=s2;
      vsign[xv2]=-1;
      if(P1[xs2]==v2){
        P1[xs2]=v1;
      }else{
        P2[xs2]=v1;
      }
      e=e+1;
      ind.push_back(i+1);
    }else if(s1>0 && s2>0 && s1!=s2){
      vsign[xv1]=-1;
      vsign[xv2]=-1;
      if(s1>s2){
        int ov1;
        if(P1[xs1]==v1){
          ov1=P2[xs1];
        }else{
          ov1=P1[xs1];
        }
        if(P1[xs2]==v2){
          P1[xs2]=ov1;
        }else{
          P2[xs2]=ov1;
        }
        vsign[ov1-1]=s2;
      }else{
        int ov2;
        if(P1[xs2]==v2){
          ov2=P2[xs2];
        }else{
          ov2=P1[xs2];
        }
        if(P1[xs1]==v1){
          P1[xs1]=ov2;
        }else{
          P2[xs1]=ov2;
        }
        vsign[ov2-1]=s1;
      }
      e=e+1;
      ind.push_back(i+1);
    }
    i=i+1;
  }
  List L=List::create(ind, P1[0], P2[0]);
  return(L);
}

// [[Rcpp::export]]
IntegerVector KASHP2(IntegerVector G, IntegerVector SHP, int n){
  for(int j=1;j<n-1;j++){
    int u;
    if(j==1){
      u=SHP[n-1];
    }else{
      u=SHP[j-2];
    }
    int w=SHP[j-1];
    int w1=G[2*w-2];
    int w2=G[2*w-1];
    if(u==w1){
      SHP[j]=w2;
    }else{
      SHP[j]=w1;
    }
  }
  return(SHP);
}
