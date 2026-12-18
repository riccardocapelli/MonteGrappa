/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

 
    Copyright (C) 2014  G. Tiana, F. Villa, Y. Zhan, R. Capelli, C.Paissoni, P. Sormanni, R. Meloni

    MonteGrappa is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.


    This program is free. We just ask you to cite in the publications you get 
    making use of    MonteGrappa the following article:

    G. Tiana, F. Villa, Y. Zhan, R. Capelli, C.Paissoni, P. Sormanni, E. Heard,
    L. Giorgetti and R. Meloni, "MonteGrappa: an iterative Monte Carlo program
    to optimize biomolecular potentials in simplified models" Comp. Phys. Comm.
    Volume 186, January 2015, Pages 93–104.     DOI: 10.1016/j.cpc.2014.09.012

   
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

/*
 * io.c
 *
 *  Created on: Sep 15, 2010
 *      Author: guido
 */
#include "montegrappa.h"
#include <errno.h>

static int par_known;			// the current line of the parameter file has a known keyword (see KeyMatch)
	
/*****************************************************************************
 Standard error function which stops the execution
 *****************************************************************************/
void Error(char *text)
{
  time_t rawtime;

  time(&rawtime);
  fprintf(stderr,"---------------------------------------------\n");
  fprintf(stderr,"Error:\n");
  fprintf(stderr,"* %s\n",text);
  fprintf(stdout,"after %3.1f s. at %s\n",(double) ( clock() / CLOCKS_PER_SEC ),
                                    asctime(localtime(&rawtime)));
  fprintf(stderr,"---------------------------------------------\n\n");
  fprintf(stderr," DON'T\n PANIC\n\n");
  #ifdef ACTIVE_MPI
  {
	int mpi_on;
	MPI_Initialized(&mpi_on);
	if (mpi_on) MPI_Abort(MPI_COMM_WORLD,1);		// do not leave the other ranks waiting
  }
  #endif
  exit(1);
}

/********************************************************************
 Sizes needed to store the polymer file: largest number of backbone
 atoms of a chain, of sidechain atoms of a backbone atom, of rotamers
 and largest atom index (+1); same line formats as ReadPolymer
 ********************************************************************/
void ScanPolymerSizes(char *fname, int npol, int *nbackmax, int *nsidemax, int *nrotmax, int *natommax)
{
	FILE *fp;
	char aux[500],keyword[100],s1[100],s2[100];
	int sec=0,iback,ia,itype,iaa,ch,move,iab,irot,iar,b1,b2,b3,iat;
	double x,y,z,ang,dih,r;

	fp = fopen(fname,"r");
	if (!fp) Error("Cannot open polymer file");

	*nbackmax = 1; *nsidemax = 1; *nrotmax = 1; *natommax = 1;
	while(fgets(aux,500,fp)!=NULL)
	{
		if (FindKeyword(aux,keyword)==1)
		{
			if (!strcmp(keyword,"backbone")) sec=1;
			else if (!strcmp(keyword,"rotamers")) sec=2;
			else sec=0;
		}
		if (sec==1 && sscanf(aux,"%d %d %99s %d %99s %d %d %lf %lf %lf %d",&iback,&ia,s1,&itype,s2,&iaa,&ch,&x,&y,&z,&move)==11)
		{
			if (iback < 0 || iback >= NRESMAX) Error("Backbone index out of range (NRESMAX too small?)");
			if (ia < 0 || ia >= NATOMMAX) Error("Atom index out of range (NATOMMAX too small?)");
			if (iback+1 > *nbackmax) *nbackmax = iback+1;
			if (ia+1 > *natommax) *natommax = ia+1;
		}
		if (sec==2 && sscanf(aux,"%d %d %d %d %d %d %d %d %99s %d %lf %lf %lf",&iab,&ch,&irot,&iar,&b1,&b2,&b3,&iat,s1,&itype,&ang,&dih,&r)==13)
		{
			if (iar < 0 || iar >= NSIDEMAX) Error("Sidechain atom index out of range (NSIDEMAX too small?)");
			if (irot < 0 || irot >= NROTMAX) Error("Rotamer index out of range (NROTMAX too small?)");
			if (iat < 0 || iat >= NATOMMAX) Error("Atom index out of range (NATOMMAX too small?)");
			if (iar+1 > *nsidemax) *nsidemax = iar+1;
			if (irot+1 > *nrotmax) *nrotmax = irot+1;
			if (iat+1 > *natommax) *natommax = iat+1;
		}
	}
	fclose(fp);
	(void) npol;
}

/********************************************************************
 Read polymer structure from file
 	 returns the number of atoms read
 ********************************************************************/
// a line of data of a chapter starts with a number: if it cannot be read, it must not be skipped silently
static void BadLine(const char *aux, const char *what)
{
	const char *c = aux;

	while (*c==' ' || *c=='\t') c++;
	if ((*c>='0' && *c<='9') || *c=='-' || *c=='+')
	{
		fprintf(stderr,"Cannot read this line of the %s:\n%s\n",what,aux);
		Error("Wrong line in input file (a name longer than 4 characters, or a missing column?)");
	}
}

void ReadPolymer(char *fname, struct s_polymer *p, FILE *flog, int npol, int debug, int *iamax, int *itypemax)
{
	int *nread;				// backbone atoms read in each chain
	int iback=0,iab,irot,iar,b1,b2,b3,iat,iaa,ia,ch,ichmax=-1,move,rr=0,itype;
	int readback=0,readside=0,readrot=0,nat_back=0;//wback[NATOMMAX];//cback[NATOMMAX];
	double ang,dih,r,x,y,z;
	char aux[500],keyword[100],at[5],aa[5],type[5];
	FILE *fp;


	fprintf(stderr," -> read polymer from %s\n",fname);
	#ifdef DEBUG
	 fprintf(flog,"read polymer from %s\n",fname); fflush(flog);
	#endif

	fp = fopen(fname,"r");
	if (!fp) Error("Cannot open polymer file");

	*iamax = -1;
	*itypemax = -1;
	for (ch=0;ch<npol;++ch) (p+ch)->nback = 0;
	nread = (int *) calloc(npol,sizeof(int));
	if (!nread) Error("Cannot allocate in ReadPolymer");

	while(fgets(aux,500,fp)!=NULL)
    	{
	     if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"backbone") ) { readback=1; readside=0; readrot=0;}
	     if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"sidechains") ) { readback=0; readside=1; readrot=0;}
	     if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"rotamers") ) { readback=0; readside=0; readrot=1;}

	     // Read backbone information
	     if ( readback==1 )
	     {
	    	 if ( sscanf( aux, "%d %d %4s %d %4s %d %d %lf %lf %lf %d", &iback, &ia,type,&itype,aa,&iaa,&ch,&x,&y,&z,&move) == 11 )
	    	 {
	    		 if (debug>3) fprintf(flog,"iback=%d ia=%3d type=%3s itype=%3d aa=%3s iaa=%3d ch=%2d x=%lf y=%lf z=%lf move=%d\n",iback,ia,type,itype,aa,iaa,ch,x,y,z,move);

	    		 if (iback < 0 || iback >= NRESMAX) Error("Backbone index out of range (NRESMAX too small?)");
	    		 if (ch < 0 || ch >= npol) Error("Chain index in polymer file is not smaller than nchains");
	    		 if (ia < 0 || ia >= NATOMMAX) Error("Atom index out of range (NATOMMAX too small?)");
	    		 if (itype < 0) Error("Negative atom type in polymer file");
	    		 (((p+ch)->back)+iback)->ia = ia;
	    		 strcpy( (((p+ch)->back)+iback)->type,type );
	    		 (((p+ch)->back)+iback)->itype = itype;
	    		 strcpy( (((p+ch)->back)+iback)->aa,aa );
	    		 (((p+ch)->back)+iback)->iaa = iaa;
	    		 ((((p+ch)->back)+iback)->pos).x = x;
	    		 ((((p+ch)->back)+iback)->pos).y = y;
	    		 ((((p+ch)->back)+iback)->pos).z = z;
	    		 (((p+ch)->back)+iback)->move = move;

//			fprintf(stderr, "%d\t %d\t%s\t%d\t%s\t%d\t%d\t%lf\t%lf\t%lf\t%d\n",iback,(((p+ch)->back)+iback)->ia,(((p+ch)->back)+iback)->type,(((p+ch)->back)+iback)->itype,(((p+ch)->back)+iback)->aa,
  //                                      (((p+ch)->back)+iback)->iaa,ch,((((p+ch)->back)+iback)->pos).x,((((p+ch)->back)+iback)->pos).y,((((p+ch)->back)+iback)->pos).z, (((p+ch)->back)+iback)->move );


	    		 //wback[ (((p+ch)->back)+iback)->ia ] = iback;				// record backbone id in the lookback table
	    		 //cback[ (((p+ch)->back)+iback)->ia ] = ch;					// record chain in the lookback table
	    		 if (ch > ichmax) ichmax = ch;								// maximum chain-id read
	    		 if (ichmax+1 > npol) Error("NPOLMAX too small in reading polymers from file");

	    		 ((p+ch)->vback)[ (((p+ch)->back)+iback)->ia ] = &(((((p+ch)->back)+iback)->pos));		// record address of cartesian coordinates
	    		 	 	 	 	 	 	 	 	 	 	 	 	 	 	 	 	 	 	 	 	 	 	// of each atom
	    		 if ( ia > *iamax ) *iamax = ia;						// maximum atom-id overall
	    		 if ( itype > *itypemax ) *itypemax = itype;				// maximum atom-type overall

	    		 if (iback+1 > (p+ch)->nback) (p+ch)->nback = iback+1;
	    		 nread[ch] ++;
	    		 nat_back ++;
	    	 }
	    	 else BadLine(aux,"backbone in the polymer file");
	     }

	     // Read rotamer information
	     if ( readrot==1 )
	     {
	    	 if ( sscanf(aux, "%d %d %d %d %d %d %d %d %4s %d %lf %lf %lf",&iab,&ch,&irot,&iar,&b1,&b2,&b3,&iat,at,&itype,&ang,&dih,&r) == 13 )
	    	 {
	    		 if (ch < 0 || ch > ichmax) Error("Reading sidechain of non-existing polymer");
	    		 if (debug>3) fprintf(flog,"iback=%3d ch=%d irot=%2d iside=%2d b1=%3d b2=%3d b3=%3d ia=%3d type=%3s itype=%3d ang=%lf %lf %lf (nback=%d)\n",iab,ch, irot,iar,b1,b2,b3,iat,at,itype,ang,dih,r,(p+ch)->nback);
	    		 if (iab < 0 || iab >= (p+ch)->nback) Error("Reading sidechain of non-existing backbone");
	    		 if (iar < 0 || iar >= NSIDEMAX) Error("Sidechain atom index out of range (NSIDEMAX too small?)");
	    		 if (irot < 0 || irot >= NROTMAX) Error("Rotamer index out of range (NROTMAX too small?)");
	    		 if (iat < 0 || iat >= NATOMMAX) Error("Atom index out of range (NATOMMAX too small?)");
	    		 if (itype < 0) Error("Negative atom type in polymer file");
	    		 if ((((p+ch)->back)+iab)->side == NULL) continue;			// nosidechains: the sidechains are not used
	    		 (((((p+ch)->back)+iab)->side)+iar)->ia = iat;
	    		 (((((p+ch)->back)+iab)->side)+iar)->itype = itype;
	    		 if ( itype > *itypemax ) *itypemax = itype;
	    		 if (iat > *iamax ) *iamax = iat;
	    		 strcpy( (((((p+ch)->back)+iab)->side)+iar)->type , at );
	    		 (((((((p+ch)->back)+iab)->side)+iar)->rot)+irot)->b1 = b1;
	    		 (((((((p+ch)->back)+iab)->side)+iar)->rot)+irot)->b2 = b2;
	    		 (((((((p+ch)->back)+iab)->side)+iar)->rot)+irot)->b3 = b3;
	    		 ((((((((p+ch)->back)+iab)->side)+iar)->rot)+irot)->ang).ang = ang;
	    		 ((((((((p+ch)->back)+iab)->side)+iar)->rot)+irot)->ang).dih = dih;
	    		 ((((((((p+ch)->back)+iab)->side)+iar)->rot)+irot)->ang).r = r;
	    		 if ( irot+1 > (((p+ch)->back)+iab)->nrot ) (((p+ch)->back)+iab)->nrot = irot+1; 		// set # of rotamers
	    		 if ( iar+1 > (((p+ch)->back)+iab)->nside ) (((p+ch)->back)+iab)->nside = iar+1;		// set number of atoms in the sidechain
	    		 rr++;
	    	 }
	    	 else BadLine(aux,"rotamers in the polymer file");
	     }

	     // Read sidechain information based on atom number (by default rotamer is in rotameric state 0)
	     if ( readside == 1 )
	     {
	    	 if ( sscanf(aux, "%d %d %d",&iab,&ch,&irot) == 3)
	    	 {
	    		 if (debug>3) fprintf(flog,"iback=%d ch=%d irot=%d\n",iab,ch,irot);
	    		 if (ch < 0 || ch > ichmax) Error("Reading rotameric state of non-existing polymer");
	    		 if (iab < 0 || iab >= (p+ch)->nback) Error("Reading rotameric state for non-existing atom");
	    		 if (irot < 0 || irot >= NROTMAX) Error("Rotamer index out of range (NROTMAX too small?)");
	    		 (((p+ch)->back)+iab)->irot = irot;
	    	 }
	    	 else BadLine(aux,"sidechains in the polymer file");
	     }
    }

	// every backbone atom from 0 to the last one must have been read, once
	for (ch=0;ch<npol;++ch)
		if (nread[ch] != (p+ch)->nback)
		{
			fprintf(stderr,"Chain %d: %d backbone atoms read, but their indices go up to %d\n",ch,nread[ch],(p+ch)->nback-1);
			Error("The backbone atoms of a chain must be numbered from 0 without gaps or repetitions");
		}
	free(nread);

	// check number of chains
	if (ichmax+1 != npol) Error("Number of chains contained in polymer file is different from that indicated in parameter file");

	// the rotameric states must exist
	for (ch=0;ch<=ichmax;++ch)
		for (iab=0;iab<(p+ch)->nback;++iab)
			if ((((p+ch)->back)+iab)->nside > 0 && (((p+ch)->back)+iab)->irot >= (((p+ch)->back)+iab)->nrot)
			{
				fprintf(stderr,"Chain %d, residue %d: rotamer %d, but only %d rotamers are defined\n",ch,iab,
					(((p+ch)->back)+iab)->irot,(((p+ch)->back)+iab)->nrot);
				Error("Rotameric state of a sidechain not defined in polymer file");
			}

	// assign addresses of sidechain position to lookback table
	for (ch=0;ch<=ichmax;++ch)
		for (iab=0;iab<(p+ch)->nback;++iab)
			for (iat=0;iat<(((p+ch)->back)+iab)->nside;++iat)
				((p+ch)->vback)[ (((((p+ch)->back)+iab)->side)+iat)->ia ] = &((((((p+ch)->back)+iab)->side)+iat)->pos);

	(*iamax) ++;		// number of atoms and of atomtypes
	(*itypemax)++;

	for (ch=0;ch<=ichmax;++ch)
		if ((p+ch)->nback==0) Error("No backbone atoms read for some chain");
	fprintf(flog,"Read %d backbone atoms in %s\n",nat_back,fname);
	fprintf(flog,"Read %d rotamers for sidechains\n",rr);
	fprintf(flog,"There are %d disjoint chains in the system.\n",ichmax+1);
	fprintf(flog,"There are %d atoms\n",*iamax);
	fprintf(flog,"There are %d atom types\n",*itypemax);

	return;
}

void SetLookbackTables(struct s_polymer *p, int nc)
{
	int iab,iat;

	// assign addresses of backbone position
	for (iab=0;iab<(p+nc)->nback;++iab)
	{
		// given the atom, find the pointer to the position vector
		((p+nc)->vback)[ (((p+nc)->back)+iab)->ia ] = &(((((p+nc)->back)+iab)->pos));
		for (iat=0;iat<(((p+nc)->back)+iab)->nside;++iat)
			((p+nc)->vback)[ (((((p+nc)->back)+iab)->side)+iat)->ia ] = &((((((p+nc)->back)+iab)->side)+iat)->pos);
	}

}

/********************************************************************
 Given a string, returns the content of square brackets, excluding
 spaces and returns 1,
 if there are no square brackets returns 0
 ********************************************************************/
int FindKeyword(char *string, char *keyword)
{
   int i=0,key=0,k=0;
   char c;

   do {
		   c = string[i];
		   if (c=='[') key=1;
		   if (c==']') key=0;
		   if (key==1 && c!=' ' && c!='[' && k<99)			// keyword has 100 characters
		   {
			   keyword[k] = c;
			   ++k;
		   }
		   ++i;

	   } while ( c != '\0' && i<500 );

	keyword[k] = '\0';

	if (!strcmp(keyword,"")) return 0;
	else return 1;
}

/********************************************************************
 Print polymer structure to file (or stdout or stderr)
 ********************************************************************/
void PrintPolymer(char *fname, struct s_polymer *p, int nchains)
{
	int i,cl=0,j,k,ic;
	FILE *fout;
	
	// decide where to write output
	if (!strcmp(fname,"stdout")) fout = stdout;
	else if (!strcmp(fname,"stderr")) fout = stderr;
	else
	{
		fout = fopen(fname,"w");
		if (!fout) Error("Cannot open polymer file for reading");
		cl=1;
	}

	// write it
	fprintf(fout,"[ backbone ]\n");
	fprintf(fout,"back\tia\ttype\titype\taa\tiaa\tch\tx\t\ty\t\tz\t\ttomove\n");
	
	for (ic=0;ic<nchains;++ic)
		for (i=0;i<(p+ic)->nback;++i)
		{
			fprintf(fout, "%d\t %d\t%s\t%d\t%s\t%d\t%d\t%lf\t%lf\t%lf\t%d\n",i,(((p+ic)->back)+i)->ia,(((p+ic)->back)+i)->type,(((p+ic)->back)+i)->itype,(((p+ic)->back)+i)->aa,
					(((p+ic)->back)+i)->iaa,ic,((((p+ic)->back)+i)->pos).x,((((p+ic)->back)+i)->pos).y,((((p+ic)->back)+i)->pos).z, (((p+ic)->back)+i)->move );
			
//			fprintf(stderr, "%d\t %d\t%s\t%d\t%s\t%d\t%d\t%lf\t%lf\t%lf\t%d\n",i,(((p+ic)->back)+i)->ia,(((p+ic)->back)+i)->type,(((p+ic)->back)+i)->itype,(((p+ic)->back)+i)->aa,
  //                                      (((p+ic)->back)+i)->iaa,ic,((((p+ic)->back)+i)->pos).x,((((p+ic)->back)+i)->pos).y,((((p+ic)->back)+i)->pos).z, (((p+ic)->back)+i)->move );

//			#ifdef	DEBUG_SHELL
			//fprintf(stderr,"ic = %d  \t i = %d \t nshell = %d\t",ic,i,(((p+ic)->back)+i)->nshell);	
//			ntshell+=(((p+ic)->back)+i)->nshell;
//			#endif
		}

//	fprintf(stderr,"NTSHELL = %d \n",ntshell);

	fprintf(fout,"\n[ rotamers ]\n");
	fprintf(fout,"back ch rot at\t b1  b2   b3\tia type itype\tang\t    dih\t      r\n");
	for (ic=0;ic<nchains;++ic)
		for (i=0;i<(p+ic)->nback;++i)
			for (j=0;j<(((p+ic)->back)+i)->nside;++j)
				for (k=0;k<(((p+ic)->back)+i)->nrot;++k)
					fprintf(fout, "%3d %3d %2d %2d\t%3d %3d %3d\t%3d %3s %3d\t%lf %lf %lf\n",i,ic,k,j,(((((((p+ic)->back)+i)->side)+j)->rot)+k)->b1,
							(((((((p+ic)->back)+i)->side)+j)->rot)+k)->b2,(((((((p+ic)->back)+i)->side)+j)->rot)+k)->b3,
							(((((p+ic)->back)+i)->side)+j)->ia,(((((p+ic)->back)+i)->side)+j)->type,(((((p+ic)->back)+i)->side)+j)->itype,
							((((((((p+ic)->back)+i)->side)+j)->rot)+k)->ang).ang,((((((((p+ic)->back)+i)->side)+j)->rot)+k)->ang).dih,
							((((((((p+ic)->back)+i)->side)+j)->rot)+k)->ang).r );

	fprintf(fout,"\n[ sidechains ]\n");
	fprintf(fout,"back\tch\tirot\n");
	for (ic=0;ic<nchains;++ic)
		for (i=0;i<(p+ic)->nback;++i)
			if ((((p+ic)->back)+i)->nrot > 0)
				fprintf(fout,"%d\t%d\t%d\n",i,ic,(((p+ic)->back)+i)->irot);


	if (cl==1) fclose(fout);
}

/********************************************************************
 The 8 columns of a coordinate in a pdb file (buf of 9 chars): 3
 decimals, fewer far from the origin, where they would not fit
 ********************************************************************/
char *PDBCoord(double x, char *buf)
{
	int d;

	for (d=3;d>0;--d)
		if (snprintf(buf,9,"%8.*f",d,x) <= 8) return buf;
	snprintf(buf,9,"%8.0f",x);
	return buf;
}

/********************************************************************
 Print pdb to stream (chains A, B, ... separated by TER from the
 25th chain on, as their names repeat)
 ********************************************************************/
void PrintPDBStream(struct s_polymer *p, int npol, FILE *fp)
{
	int i,j,ch;
	char cc,bx[9],by[9],bz[9];
	struct s_back *b;
	struct s_side *s;

	fprintf(fp,"TITLE %s\n",p->title);

	for (ch=0;ch<npol;++ch)
	{
		cc = 'A' + ch%26;
		for (i=0;i<(p+ch)->nback;++i)
	      {
			  b = ((p+ch)->back)+i;
	          fprintf(fp,"ATOM  %5d  %-4s%3s %c%4d    %s%s%s\n",b->ia,b->type,b->aa,cc,b->iaa,
	        		  PDBCoord(b->pos.x,bx),PDBCoord(b->pos.y,by),PDBCoord(b->pos.z,bz));

	          for (j=0;j<b->nside;++j)
	          {
	        	  s = (b->side)+j;
	        	  fprintf(fp,"ATOM  %5d  %-4s%3s %c%4d    %s%s%s\n",s->ia,s->type,b->aa,cc,b->iaa,
	        			  PDBCoord(s->pos.x,bx),PDBCoord(s->pos.y,by),PDBCoord(s->pos.z,bz));
	          }
	      }
        if (npol>=24) fprintf(fp,"TER\n");
	}
	fprintf(fp,"ENDMDL\n");

	#ifdef DEBUG
	 fflush(fp);
	#endif
}

/********************************************************************
 Allocate structure and read MC parameters
 ********************************************************************/
struct s_mc_parms *ReadMcParms(char *fname, int restart)
{
	int i,chk;
	struct s_mc_parms *x;
	char aux[1000],nlog[1000],trjformat[20]="pdb";
	FILE *fp;
	
	x = calloc(1,sizeof(struct s_mc_parms));
	if (!x) Error("Cannot allocate mc_parms");

	#ifdef STEMPERING
	int r;
	double input_temp[NTEMPMAX],input_g[NTEMPMAX],dumb;
	x->p = (struct st_stuff *) calloc(1,sizeof(struct st_stuff));

	strcpy((x->p)->st_nftout,"temperatures.dat");
        strcpy((x->p)->st_nfdos,"dos.dat");
        strcpy((x->p)->st_nfthe,"");
        strcpy((x->p)->st_nfdumb,"");
        strcpy((x->p)->st_nfdumb2,"");
        strcpy((x->p)->st_nfhisto,"");
        strcpy((x->p)->st_anneal,"");
        strcpy((x->p)->st_nfthe,"thermdodyn.dat");
        strcpy((x->p)->st_nftout,"temperatures.dat");
        strcpy((x->p)->st_nfdumb,"dumb.dat");
        strcpy((x->p)->st_pdbnf,"harvest.pdb");
	
	(x->p)->st_nprint = 1;
        (x->p)->st_k = 1.;
        (x->p)->st_p_new = 1.;          // >0 means not using it
        (x->p)->st_ntempmax = 30;
        (x->p)->st_ntemp = 1;
        (x->p)->st_debug = 0;
        (x->p)->st_pthresh = 0;
        (x->p)->st_nstep_adj = 100000;
        (x->p)->st_nprintt = 500000;
        (x->p)->st_keepall = 0;
        (x->p)->st_paranoid = 0;
        (x->p)->st_oldh = NULL;
        (x->p)->st_npre = 0;
        (x->p)->st_hthresh = 0.70;
        (x->p)->st_restart = -1;
        (x->p)->st_binthresh = 0;
        (x->p)->st_tonlyadd = 0;
        (x->p)->st_nkeepold = 0;
        (x->p)->st_sum = 0;
        (x->p)->st_removet = 99;
        (x->p)->st_tstop=0;
        (x->p)->st_tnorm=0;
        (x->p)->st_noadjust = 0;
        (x->p)->st_nfail1=0;
        (x->p)->st_nfail2=20;
        (x->p)->st_phthresh = 0.1;
        (x->p)->st_ignoreb=0;
        (x->p)->st_deltat=0;
        (x->p)->st_gmethod=0;
        (x->p)->st_ttarget = 0;
        (x->p)->st_ttarget_harvest = 0;
        (x->p)->st_printpdb=1000;

	#endif

	fp = fopen(fname,"r");
	if (!fp) Error("Cannot open parameter file");

	// defaults

	x->npol = -1;
	x->nstep = 100000;
	x->seed = -1;
	x->dw_flip = 30;
	x->dw_pivot = 10.;
	x->dw_mpivot = 1.;
	x->dw_lpivot = 1.;
	x->dw_mflip = 30.;
	x->dx_com = 1.;
	x->dx_clm = 1.;
	x->avb_rin = 0.;
	x->avb_pin = 0.5;
	x->cbmc_n = 6;
	x->cbmc_k = 8;
	x->dtheta=1.;
	x->randdw = 1;
	x->nprinttrj = 1000;
	x->nprintlog = 1000;
	x->ncheckpoint = 0;
	x->tcheckpoint = 600;
	x->tmginfo = 60;
	strcpy(x->fntrj,"traj");
	x->r2shell = 6.;
	x->ntemp = 0;
	x->debug = 0;
	x->shell = 0;
	x->nshell = 10;
	x->nmul_mpivot = 3;
	x->nmul_lpivot = 3;
	x->nmul_mflip=100;
	for (i=0;i<NMOVES;++i) x->movetype[i] = -1;
	x->nosidechains=0;
	strcpy(nlog,"montegrappa.log");
	x->noangpot=0;
	x->nodihpot=0;
	x->nohfields=0;
	x->echeck=0;
	x->cells=-1;
	x->nprintobs=0;
	strcpy(x->fne,"energy");
	strcpy(x->flastp,"last");
	strcpy(x->fnproc,"proc");	
	x->nprinte = 1000;
	x->nrun = 1;
	x->always_restart = 0;
	x->record_native = 0;
	x->disentangle = 0;
	x->r_cloose = 0.5;
	x->a_cloose = -1;
	x->d_cloose = -1;
	x->chi2start =0;
	x->bgs_a=2;
	x->bgs_b=1;
	x->r_contact=5.;
	#ifdef OPTIMIZEPOT
	strcpy(x->fnop,"");
	strcpy(x->op_minim,"none");
	x->op_deltat = 10000;
	x->op_itermax = 1000;
	x->op_step=1.;
	x->op_stop=0.1;
	x->op_T = 1;
	x->op_print = 100;
	x->op_emin = -9E19;
	x->op_emax = 9E19;
	x->op_wait = 0;
	x->op_r = 3.;
	x->op_r0 = 1.;
	#endif
	x->hb=0;
	#ifdef ACTIVE_MPI
	x->nstep_exchange = 10000;
	x->iT_bias = NREPMAX;			// no rank switches movebias off (it was 0: all of them did, with shells)
	#endif
	x->nreplicas=1;
//ASTEMPERING	
	x->nconf=-1;



	while(fgets(aux,1000,fp)!=NULL)
	{
		// keywords are matched at the beginning of the line: drop the blanks before them
		{
			size_t nb = strspn(aux," \t");
			if (nb) memmove(aux,aux+nb,strlen(aux+nb)+1);
		}
		par_known = 0;
		ReadParD(aux,"nconf",&(x->nconf));

		ReadParD(aux,"nchains",&(x->npol));
		ReadParLLU(aux,"nstep",&(x->nstep));
		ReadParL(aux,"seed",&(x->seed));
		ReadParF(aux,"dw_flip",&(x->dw_flip));
		ReadParF(aux,"dw_pivot",&(x->dw_pivot));
		ReadParF(aux,"dw_mpivot",&(x->dw_mpivot));
		ReadParF(aux,"dw_lpivot",&(x->dw_lpivot));
		ReadParF(aux,"dw_mflip",&(x->dw_mflip));
		ReadParF(aux,"dx_com",&(x->dx_com));
		ReadParF(aux,"dtheta",&(x->dtheta));
		ReadParF(aux,"dx_clm",&(x->dx_clm));
		ReadParF(aux,"avb_rin",&(x->avb_rin));
		ReadParF(aux,"avb_pin",&(x->avb_pin));
		ReadParD(aux,"randdw",&(x->randdw));
		ReadParD(aux,"nprinttrj",&(x->nprinttrj));
		ReadParD(aux,"nprintlog",&(x->nprintlog));
		ReadParD(aux,"nprinte",&(x->nprinte));
		ReadParD(aux,"ncheckpoint",&(x->ncheckpoint));
		ReadParD(aux,"tcheckpoint",&(x->tcheckpoint));
		ReadParD(aux,"tmginfo",&(x->tmginfo));
		ReadParS(aux,"traj",x->fntrj);
		ReadParS(aux,"trjformat",trjformat);
		ReadParS(aux,"logfile",nlog);
		ReadParS(aux,"lastp",x->flastp);
		ReadParS(aux,"efile",x->fne);
		ReadParS(aux,"procfile",x->fnproc);
		ReadParF(aux,"r2shell",&(x->r2shell));
		ReadParF(aux,"r_contact",&(x->r_contact));
		ReadParD(aux,"ntemp",&(x->ntemp));
		ReadParD(aux,"debug",&(x->debug));
		ReadParN(aux,"shell",&(x->shell));
		ReadParD(aux,"nshell",&(x->nshell));
		ReadParD(aux,"nmul_mpivot",&(x->nmul_mpivot));
		ReadParD(aux,"nmul_lpivot",&(x->nmul_lpivot));
		ReadParD(aux,"nmul_mflip",&(x->nmul_mflip));
		ReadParD(aux,"flip",&(x->movetype[0]));
		ReadParD(aux,"pivot",&(x->movetype[1]));
		ReadParD(aux,"mpivot",&(x->movetype[2]));
		ReadParD(aux,"sidechain",&(x->movetype[3]));
		ReadParD(aux,"lpivot",&(x->movetype[4]));
		ReadParD(aux,"mflip",&(x->movetype[5]));
		ReadParD(aux,"movecom",&(x->movetype[6]));
		ReadParD(aux,"movebias",&(x->movetype[7]));
		ReadParD(aux,"moverot",&(x->movetype[8]));
		ReadParD(aux,"comcluster",&(x->movetype[9]));
		ReadParD(aux,"rotcluster",&(x->movetype[10]));
		ReadParD(aux,"backrub",&(x->movetype[11]));
                ReadParD(aux,"backsiderub",&(x->movetype[12]));
		ReadParD(aux,"avbmc",&(x->movetype[13]));
		ReadParD(aux,"cbmc",&(x->movetype[14]));
		ReadParD(aux,"nmax_cbmc",&(x->cbmc_n));
		ReadParD(aux,"ntrial_cbmc",&(x->cbmc_k));
		ReadParF(aux,"r_cloose",&(x->r_cloose));
		ReadParF(aux,"a_cloose",&(x->a_cloose));
		ReadParF(aux,"d_cloose",&(x->d_cloose));
		ReadParN(aux,"nosidechain",&(x->nosidechains));
		ReadParN(aux,"noangpot",&(x->noangpot));
		ReadParN(aux,"stempering",&(x->stempering));
		ReadParN(aux,"nodihpot",&(x->nodihpot));
		ReadParN(aux,"nohfields",&(x->nohfields));
		ReadParN(aux,"echeck",&(x->echeck));
		ReadParD(aux,"cells",&(x->cells));
		ReadParD(aux,"nprintobs",&(x->nprintobs));
		ReadParN(aux,"disentangle",&(x->disentangle));
		ReadParD(aux,"nrun",&(x->nrun));
		ReadParN(aux,"always_restart",&(x->always_restart));
		ReadParN(aux,"record_native",&(x->record_native));
		ReadParN(aux,"hb",&(x->hb));
		ReadParN(aux,"do_anneal",&(x->anneal));
		ReadParD(aux,"anneal_often",&(x->anneal_often));
		ReadParD(aux,"anneal_step",&(x->anneal_step));
		ReadParD(aux,"anneal_recov",&(x->anneal_recov));
		ReadParF(aux,"anneal_t",&(x->anneal_t));
		ReadParD(aux,"iT_bias",&(x->iT_bias));
		ReadParD(aux,"models",&(x->nreplicas));	
#ifdef STEMPERING

	if (!strncmp(aux,"st_method",9))
        if ( !sscanf(aux,"st_method %14s",(x->p)->st_method) ) FatalError("Cannot read method in inputfile");

       if (!strncmp(aux,"st_anneal",9))
         if ( !sscanf(aux,"st_anneal %14s",(x->p)->st_anneal) ) FatalError("Cannot read anneal in inputfile");

       if (!strncmp(aux,"st_ntmax",8))
        if ( !sscanf(aux,"st_ntmax %d",&(x->p)->st_ntempmax) ) FatalError("Cannot read ntmax in inputfile");

       if (!strncmp(aux,"st_nstep",8))
         if ( !sscanf(aux,"st_nstep %d",&(x->p)->st_nstep) ) FatalError("Cannot read nstep in inputfile");

       if (!strncmp(aux,"st_preamble",11))
          if ( !sscanf(aux,"st_preamble %d",&(x->p)->st_npre) ) FatalError("Cannot read nstep in inputfile");

       if (!strncmp(aux,"st_nsadj",8))
         if ( !sscanf(aux,"st_nsadj %d",&(x->p)->st_nstep_adj) ) FatalError("Cannot read nsadj in inputfile");

       if (!strncmp(aux,"st_nprint",9))
         if ( !sscanf(aux,"st_nprint %d",&(x->p)->st_nprint) ) FatalError("Cannot read nprint in inputfile");

        if (!strncmp(aux,"st_printpdb",11))
         if ( !sscanf(aux,"st_printpdb %d",&(x->p)->st_printpdb) ) FatalError("Cannot read printpdb in inputfile");

       if (!strncmp(aux,"st_nprntt",9))
          if ( !sscanf(aux,"st_nprntt %d",&(x->p)->st_nprintt) ) FatalError("Cannot read nprntt in inputfile");

       if (!strncmp(aux,"st_ntemp",8))
         if ( !sscanf(aux,"st_ntemp %d",&(x->p)->st_ntemp) ) FatalError("Cannot read ntemp in inputfile");

       if (!strncmp(aux,"st_debug",8))
          if ( !sscanf(aux,"st_debug %d",&(x->p)->st_debug) ) FatalError("Cannot read debug in inputfile");

	 if (!strncmp(aux,"st_temperatures",15))
       {
           if ((x->p)->st_ntemp == 0) FatalError("You must specify ntemp before listing the temperatures");
           if ((x->p)->st_ntemp > NTEMPMAX) FatalError("st_ntemp larger than NTEMPMAX");
           for (i=0;i<(x->p)->st_ntemp;++i)
           {
                   r = fscanf(fp,"%lf %lf",&input_temp[i],&dumb);
                   if (r==2) input_g[i] = dumb;
                   else if (r==1) input_g[i] = 0.;
                   else FatalError("Cannot read temperature in inputfile");
           }
       }

       if (!strncmp(aux,"st_emin",7))
         if ( !sscanf(aux,"st_emin %lf",&(x->p)->st_emin) ) FatalError("Cannot read emin in inputfile");

       if (!strncmp(aux,"st_emax",7))
          if ( !sscanf(aux,"st_emax %lf",&(x->p)->st_emax) ) FatalError("Cannot read emax in inputfile");

       if (!strncmp(aux,"st_ebin",7))
          if ( !sscanf(aux,"st_ebin %lf",&(x->p)->st_ebin) ) FatalError("Cannot read bin in inputfile");

       if (!strncmp(aux,"st_tfile",8))
          if ( !sscanf(aux,"st_tfile %49s",(x->p)->st_nftout) ) FatalError("Cannot read tfile in inputfile");

       if (!strncmp(aux,"st_thefile",10))
          if ( !sscanf(aux,"st_thefile %49s",(x->p)->st_nfthe) ) FatalError("Cannot read thefile in inputfile");

       if (!strncmp(aux,"st_dosfile",10))
          if ( !sscanf(aux,"st_dosfile %49s",(x->p)->st_nfdos) ) FatalError("Cannot read dosfile in inputfile");

       if (!strncmp(aux,"st_histofile",12))
           if ( !sscanf(aux,"st_histofile %49s",(x->p)->st_nfhisto) ) FatalError("Cannot read histofile in inputfile");

       if (!strncmp(aux,"st_dumbfile",11))
          if ( !sscanf(aux,"st_dumbfile %49s",(x->p)->st_nfdumb) ) FatalError("Cannot read dumbfile in inputfile");

       if (!strncmp(aux,"st_currentdumbfile",18))
          if ( !sscanf(aux,"st_currentdumbfile %49s",(x->p)->st_nfdumb2) ) FatalError("Cannot read currentdumbfile in inputfile");

       if (!strncmp(aux,"st_k_new",8))
           if ( !sscanf(aux,"st_k_new %lf",&(x->p)->st_k) ) FatalError("Cannot read k_new in inputfile");

       if (!strncmp(aux,"st_lpthresh",11))
           if ( !sscanf(aux,"st_lpthresh %lf",&(x->p)->st_pthresh) ) FatalError("Cannot read lpthresh in inputfile");

 if (!strncmp(aux,"st_hthresh",10))
                 if ( !sscanf(aux,"st_hthresh %lf",&(x->p)->st_hthresh) ) FatalError("Cannot read hthresh in inputfile");

       if (!strncmp(aux,"st_keepall",10)) (x->p)->st_keepall = 1;

       if (!strncmp(aux,"st_paranoid",11)) (x->p)->st_paranoid = 1;

       if (!strncmp(aux,"st_restart",10))
           if ( !sscanf(aux,"st_restart %d",&(x->p)->st_restart) ) FatalError("Cannot read restart in inputfile");

       if (!strncmp(aux,"st_lp_new",9))
           if ( !sscanf(aux,"st_lp_new %lf",&(x->p)->st_p_new) ) FatalError("Cannot read lp_new in inputfile");

       if (!strncmp(aux,"st_t_only_add",13))
                 if ( !sscanf(aux,"st_t_only_add %lf",&(x->p)->st_tonlyadd) ) FatalError("Cannot read t_only_add in inputfile");

       if (!strncmp(aux,"st_binthresh",12))
                        if ( !sscanf(aux,"st_binthresh %lf",&(x->p)->st_binthresh) ) FatalError("Cannot read binthresh in inputfile");

       if (!strncmp(aux,"st_nkeepold",11))
           if ( !sscanf(aux,"st_nkeepold %d",&(x->p)->st_nkeepold) ) FatalError("Cannot read nkeepold in inputfile");

       if (!strncmp(aux,"st_sumoldhisto",14))
           if ( !sscanf(aux,"st_sumoldhisto %d",&(x->p)->st_sum) ) FatalError("Cannot read sumoldhisto in inputfile");

       if (!strncmp(aux,"st_removet",10))
           if ( !sscanf(aux,"st_removet %d",&(x->p)->st_removet) ) FatalError("Cannot read removet in inputfile");

       if (!strncmp(aux,"st_tstop",8))
           if ( !sscanf(aux,"st_tstop %lf",&(x->p)->st_tstop) ) FatalError("Cannot read tstop in inputfile");


 if (!strncmp(aux,"st_ttarget",10))
           if ( !sscanf(aux,"st_ttarget %lf",&(x->p)->st_ttarget) ) FatalError("Cannot read ttarget in inputfile");

       if (!strncmp(aux,"st_tnorm",8))
           if ( !sscanf(aux,"st_tnorm %lf",&(x->p)->st_tnorm) ) FatalError("Cannot read tnorm in inputfile");

        if (!strncmp(aux,"st_nfail1",9))
           if ( !sscanf(aux,"st_nfail1 %d",&(x->p)->st_nfail1) ) FatalError("Cannot read nfail1 in inputfile");

        if (!strncmp(aux,"st_nfail2",9))
           if ( !sscanf(aux,"st_nfail2 %d",&(x->p)->st_nfail2) ) FatalError("Cannot read nfail2 in inputfile");

        if (!strncmp(aux,"st_phthresh",11))
               if ( !sscanf(aux,"st_phthresh %lf",&(x->p)->st_phthresh) ) FatalError("Cannot read phthresh in inputfile");

        if (!strncmp(aux,"st_ignoreb",10))
                if ( !sscanf(aux,"st_ignoreb %d",&(x->p)->st_ignoreb) ) FatalError("Cannot read ignoreb in inputfile");

        if (!strncmp(aux,"st_deltat",9))
                if ( !sscanf(aux,"st_deltat %lf",&(x->p)->st_deltat) ) FatalError("Cannot read deltat in inputfile");
        if (!strncmp(aux,"st_gmethod",10))
                if ( sscanf(aux,"st_gmethod %d",&(x->p)->st_gmethod)!=1 || (x->p)->st_gmethod<0 || (x->p)->st_gmethod>1 ) FatalError("st_gmethod must be 0 (free energy) or 1 (average energy)");
        if (!strncmp(aux,"st_pdbnf",8))
                if ( !sscanf(aux,"st_pdbnf %499s",(x->p)->st_pdbnf) ) FatalError("Cannot read pdbnf in inputfile");


    

        if (!strcmp((x->p)->st_anneal,"sigma")) (x->p)->st_p_new = 0;
        else if (!strcmp((x->p)->st_anneal,"prob"))     (x->p)->st_k = 0;




		#endif


		#ifdef OPTIMIZEPOT
		 ReadParS(aux,"op_minim",(x->op_minim));
		 ReadParS(aux,"op_file",x->fnop);
		 ReadParD(aux,"op_deltat",&(x->op_deltat));
		 ReadParD(aux,"op_itermax",&(x->op_itermax));
		 ReadParD(aux,"op_print",&(x->op_print));
		 ReadParD(aux,"op_wait",&(x->op_wait));
		 ReadParF(aux,"op_step",&(x->op_step));
		 ReadParF(aux,"op_stop",&(x->op_stop));
		 ReadParF(aux,"op_tchi2",&(x->op_tchi2));
		 ReadParF(aux,"op_neff",&(x->op_neff));
		 ReadParN(aux,"op_allreplicas",&(x->op_allreplicas));
		 ReadParF(aux,"op_T",&(x->op_T));
		 ReadParF(aux,"op_emin",&(x->op_emin));
		 ReadParF(aux,"op_emax",&(x->op_emax));
		 ReadParF(aux,"op_rw",&(x->op_r));
		 ReadParF(aux,"op_r0",&(x->op_r0));
		 ReadParD(aux,"nmul_local",&(x->nmul_local));
		 ReadParF(aux,"bgs_a",&(x->bgs_a));
		 ReadParF(aux,"bgs_b",&(x->bgs_b));
		#endif
		#ifdef ACTIVE_MPI
		 ReadParD(aux,"step_exchange",&(x->nstep_exchange));
		 
		#endif
		#ifndef ACTIVE_MPI
		ReadParF(aux,"Temp",&(x->T));
		#endif

		#ifdef ACTIVE_MPI
		if (!strncmp(aux,"temperatures",12))
       		{
    	   		if (x->ntemp==0) Error("You must specify ntemp before listing the temperatures");
			if(x->ntemp>NREPMAX) Error("NREPMAX too small");
			int r;
			fprintf(stderr, "- PT Temperatures:\n");
			for(i=0;i<x->ntemp;++i)
			{
				r = fscanf(fp,"%lf",&(x->T[i]));
				if(r!=1) Error("Cannot read temperature in inputfile");
				fprintf(stderr,"  rank %d\t%f\n",i,x->T[i]);
    			}
			fprintf(stderr,"\n");
      		}

		 if (!strncmp(aux,"replicas",8)&& x->nreplicas!=1)
                {
                        if (x->ntemp==0) Error("You must specify ntemp before listing the replicas");
                        if(x->ntemp>NREPMAX) Error("NREPMAX too small");
                        int r;
			
                        fprintf(stderr, "- PT Replicas:\n");
                        for(i=0;i<x->ntemp;++i)
                        {
                                r=fscanf(fp,"%255s",x->input_names[i]);
                                if(r!=1) Error("Cannot read replica");
                                fprintf(stderr,"  rank %d\t%s\t",i,(x->input_names[i]));
                        }
                        fprintf(stderr,"\n");
                }

	
		#endif
		// a keyword that nothing reads (a typing error?) must not pass unnoticed; the keywords of parallel and
		// simulated tempering are read only by the executables compiled for them
		if (!par_known && aux[0] && aux[0]!='\n' && aux[0]!='\r' && aux[0]!='#' && !(aux[0]>='0' && aux[0]<='9') && aux[0]!='-' && aux[0]!='+' && aux[0]!='.'
			&& strncmp(aux,"st_",3))
		{
			static const char *other[] = {"ntemp","temperatures","step_exchange","replicas","models","stempering",NULL};
			char word[100];
			int q,found=0;

			if (sscanf(aux,"%99s",word)==1)
			{
				for (q=0;other[q];++q) if (!strcmp(word,other[q])) found = 1;
				if (!found) fprintf(stderr,"WARNING: unknown keyword \"%s\" in the parameter file (ignored)\n",word);
			}
		}
	}
	fclose(fp);
//	#ifndef ACTIVE_MPI
//	if((x->ntemp)!=1) Error("ntemp must be 1");
//	#endif

	if(x->nrun>1 && !strcmp(x->op_minim,"none")) fprintf(stderr,"WARNING: nrun > 1 without optimization parameters\n");
	if(strcmp(x->op_minim,"none") && strcmp(x->op_minim,"sample")) Error("op_minim must be none or sample");
	if(x->op_tchi2<0) Error("op_tchi2 must not be negative");
	if(x->op_neff<0 || x->op_neff>=1) Error("op_neff must be in [0,1)");

	#ifndef STEMPERING
	if(x->stempering) Error("Please compile with version=STEMPERING if you want to enable simulated tempering!!!\n");	
	#endif
	
	// the neighbour lists (shells) missed the pairs that came into range between their updates, after the moves
	// that did not mark what they moved, or when a move went beyond their skin: the cell list does the same job exactly
	if (x->shell)
	{
		fprintf(stderr,"WARNING: the neighbour lists (shell, r2shell, nshell) are no longer used: the cell list (keyword cells) replaces them\n");
		x->shell = 0;
	}

	// check compulsory data
	if (x->npol<1) Error("no chain defined in parameter file");
	chk=-1;
	for (i=0;i<NMOVES;++i) if ( x->movetype[i] != -1 ) chk=1;
	if (chk==-1) Error("No move type defined");
	for (i=0;i<NMOVES;++i)
		if (x->movetype[i]==0 || x->movetype[i]<-1) Error("The frequency of a move must be at least 1 (every step); leave the keyword out to switch the move off");
	if (x->movetype[7] != -1 && x->nmul_local < 3) Error("movebias needs nmul_local (at least 3)");
	if (x->movetype[13] != -1 && (x->avb_rin <= 0 || x->avb_pin <= 0 || x->avb_pin >= 1))
		Error("avbmc needs avb_rin > 0 and 0 < avb_pin < 1");
	if (x->movetype[14] != -1 && (x->cbmc_n < 1 || x->cbmc_k < 1)) Error("cbmc needs nmax_cbmc and ntrial_cbmc of at least 1");
	if (!strcmp(trjformat,"dcd")) x->trjdcd = 1;
	else if (strcmp(trjformat,"pdb")) Error("trjformat must be pdb or dcd");
	#ifdef ACTIVE_MPI
	if (x->ncheckpoint<=0) x->ncheckpoint = 100000;		// replicas must write their checkpoints at the same step
	if (x->ntemp>1 && x->nstep_exchange<2) Error("step_exchange must be at least 2 (even and odd pairs exchange in turn)");
	if (x->ntemp<1) Error("ntemp and temperatures must be defined");
	for (i=0;i<x->ntemp;++i)
		if (x->T[i] <= 0) Error("Temperatures must be positive");
	#else
	if (x->T <= 0) Error("Temperature (keyword Temp) must be defined and positive");
	#endif


	x->flog=fopen(nlog,restart ? "a" : "w");				// a restart continues the log
	if (!x->flog) Error("Cannot open log file");
	


	#ifdef STEMPERING
	if (x->stempering){
	// (st_restart only writes RESTART_ST, as the manual says: it also read it here, failing at the first run and
	//  overwriting the temperatures at the following ones; a simulation is restarted from the checkpoint)

        if ((x->p)->st_debug>0)
        {
                fprintf(stderr,"\n************************************\n");
                fprintf(stderr,"* SIMULATED TEMPERING              *\n");
                fprintf(stderr,"************************************\n\n");
                fflush(stderr);

                if (!strcmp((x->p)->st_method,"stempering") || !strcmp((x->p)->st_method,"adaptive"))
                        fprintf(stderr,"method =\t%s\n",(x->p)->st_method);
                else FatalError("Method not known");
                fprintf(stderr,"ntempmax = \t%d\n",(x->p)->st_ntempmax);
                fprintf(stderr,"ntemp = \t%d\n",(x->p)->st_ntemp);
                fprintf(stderr,"temperatures:\n");
                for (i=0;i<(x->p)->st_ntemp;++i)
                        fprintf(stderr,"T[%d] = %lf\n",i,input_temp[i]);
                fprintf(stderr,"weights:\n");
                for (i=0;i<(x->p)->st_ntemp;++i)
                        fprintf(stderr,"g[%d] = %lf\n",i,input_g[i]);
                fprintf(stderr,"nstep = \t%d\n",(x->p)->st_nstep);
                if (!strcmp((x->p)->st_method,"adaptive"))
                                fprintf(stderr,"nsadj = \t%d\n",(x->p)->st_nstep_adj);
                if ((x->p)->st_npre>0) fprintf(stderr,"preamble = \t%d\n",(x->p)->st_npre);
                fprintf(stderr,"nprint = \t%d\n",(x->p)->st_nprint);
                fprintf(stderr,"nprintt = \t%d\n",(x->p)->st_nprintt);
                fprintf(stderr,"debug = \t%d\n",(x->p)->st_debug);
                fprintf(stderr,"emin = \t\t%lf\n",(x->p)->st_emin);
                fprintf(stderr,"emax = \t\t%lf\n",(x->p)->st_emax);
                fprintf(stderr,"ebin = \t\t%lf\n",(x->p)->st_ebin);
                fprintf(stderr,"nbin = \t\t%d\n",(int)(((x->p)->st_emax-(x->p)->st_emin)/(x->p)->st_ebin));
                fprintf(stderr,"binthresh = \t%lf\n",(x->p)->st_binthresh);
                fprintf(stderr,"phthresh = \t%lf\n",(x->p)->st_phthresh);
                if ((x->p)->st_tstop>0) fprintf(stderr,"tstop = \t\t%lf\n",(x->p)->st_tstop);
                if ((x->p)->st_tnorm>0) fprintf(stderr,"tnorm = \t\t%lf\n",(x->p)->st_tnorm);

                if (!strcmp((x->p)->st_anneal,"sigma"))
                {
                        fprintf(stderr,"Anneal = \tproportionally to energy stdev\n");
                        fprintf(stderr,"k_new = \t%lf\n",(x->p)->st_k);
                }


	else if (!strcmp((x->p)->st_anneal,"prob"))
                {
                        fprintf(stderr,"Anneal = \tsetting wished exchange probability\n");
                        fprintf(stderr,"p_new = \t%lf\n",(x->p)->st_p_new);
                }
                else
                        fprintf(stderr,"Anneal = \tnone (fixed range of temperatures\n");

                if ((x->p)->st_removet>0)
                {
                        if ((x->p)->st_pthresh<0)
                                fprintf(stderr,"lpthresh = \t%lf (to reduce the number of temperatures)\n",(x->p)->st_pthresh);
                        else if ((x->p)->st_pthresh>8)
                                fprintf(stderr,"lpthresh = automatically calculated\n");
                        fprintf(stderr,"removet = \t%d\n",(x->p)->st_removet);
                }
                fprintf(stderr,"hthresh = \t%lf (to keep a histogram)\n",(x->p)->st_hthresh);

                if ((x->p)->st_keepall==1 && (x->p)->st_nkeepold==0) fprintf(stderr,"Calculate g(E) from all past history\n");
                else if ((x->p)->st_keepall==1) fprintf(stderr,"Calculate g(E) from last %d histograms\n",(x->p)->st_nkeepold);
                if ((x->p)->st_keepall==1 && (x->p)->st_sum==1) fprintf(stderr,"Sum together histograms with same temperature\n");
                if ((x->p)->st_keepall==1 && (x->p)->st_sum==2) fprintf(stderr,"Delete histograms with same temperature than newer\n");

                if ((x->p)->st_paranoid==1) fprintf(stderr,"Be paranoid\n");
                if ((x->p)->st_tonlyadd>0) fprintf(stderr,"Below T=%lf, only add temperatures\n",(x->p)->st_tonlyadd);
                if (strcmp((x->p)->st_nfhisto,"")) fprintf(stderr,"Write histograms to %s\n",(x->p)->st_nfhisto);
        }

        // Check the allocation dimensions

        if (NHISTOMAX>NTEMPMAX) FatalError("NHISTOMAX should be smaller than NTEMPMAX");
        if ((x->p)->st_ntempmax>NTEMPMAX) FatalError("ntmax should be smaller than NTEMPMAX");
        if ((x->p)->st_ntempmax>NHISTOMAX) FatalError("st_ntmax cannot exceed 150 (NHISTOMAX)");
        if ((x->p)->st_ntemp>(x->p)->st_ntempmax) FatalError("ntemp should be smaller than ntmax");

        // Initialize common stuff (a restart continues the file, cut back to the checkpoint by Do_MC)
        (x->p)->st_ftout = fopen((x->p)->st_nftout,restart ? "a" : "w");
        if ((x->p)->st_ftout==NULL) FatalError("Error opening 'tfile' for writing");
        if (!restart) fprintf((x->p)->st_ftout,"# STEP\tTEMP\tNTEMP\n");
        (x->p)->st_f = NULL;
        (x->p)->st_nbin = (int) (((x->p)->st_emax-(x->p)->st_emin)/(x->p)->st_ebin) + 1;
        
	(x->p)->st_h = AlloDoubleMat((x->p)->st_ntempmax,(x->p)->st_nbin);
        (x->p)->st_binok = AlloInt((x->p)->st_nbin);
        (x->p)->st_htmp = AlloDoubleMat(NHISTOMAX,(x->p)->st_nbin);
    fprintf(stderr,"allocate htmp %dx%d\n",NHISTOMAX,(x->p)->st_nbin);

        (x->p)->st_out = AlloDoubleMat(4,NTBIN);
        (x->p)->st_boltzp = AlloDoubleMat(NHISTOMAX,(x->p)->st_nbin);

        // Initialize standard simulated tempering
        if (!strcmp((x->p)->st_method,"stempering"))
        {
                if ((x->p)->st_ntemp<2) FatalError("You need more than two tempering to make a stempering");
                (x->p)->st_nm = 1;
                (x->p)->st_temp = AlloDouble((x->p)->st_ntemp);
                (x->p)->st_nalloc = (x->p)->st_ntemp;
                (x->p)->st_g = AlloDouble((x->p)->st_ntemp);
                (x->p)->st_prob_down = AlloDouble((x->p)->st_ntemp);
                (x->p)->st_prob_up = AlloDouble((x->p)->st_ntemp);
                (x->p)->st_counts = AlloInt((x->p)->st_ntemp);

                for (i=0;i<(x->p)->st_ntemp;++i)
                {
                        (x->p)->st_temp[i] = input_temp[i];
                        (x->p)->st_g[i] = input_g[i];
                }
        }

        // Initialize adaptive simulated tempering
         else if (!strcmp((x->p)->st_method,"adaptive"))
        {
                (x->p)->st_nm = 2;
                (x->p)->st_temp = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_nalloc = (x->p)->st_ntempmax;
                (x->p)->st_g = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_prob_down = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_prob_up = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_counts = AlloInt((x->p)->st_ntempmax);
                (x->p)->st_f = AlloDouble((x->p)->st_ntempmax > NHISTOMAX ? (x->p)->st_ntempmax : NHISTOMAX);		// also f of the pile of old histograms
                (x->p)->st_reliable_lg = AlloDouble((x->p)->st_nbin);
                (x->p)->st_current_lg = AlloDouble((x->p)->st_nbin);
                (x->p)->st_reliable_t = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_reliable_g = AlloDouble((x->p)->st_ntempmax);

                for (i=0;i<(x->p)->st_ntemp;++i)
                        (x->p)->st_g[i] = input_g[i];

                if ((x->p)->st_keepall==1)
                {
                        (x->p)->st_oldh = AlloDoubleMat(NHISTOMAX,(x->p)->st_nbin);
                        (x->p)->st_oldt = AlloDouble(NHISTOMAX);
                        (x->p)->st_oldt_iter = AlloInt(NHISTOMAX);
                        (x->p)->st_noldt = 0;

                        if ((x->p)->st_debug>0) fprintf(stderr,"Allocate memory to keep all histograms up to %d.\n",NHISTOMAX);
                }

                //(x->p)->st_fpacc = fopen("accept.dat","w");
                //if (!(x->p)->st_fpacc) FatalError("cannot open accetp.dat");

        }

        for (i=0;i<(x->p)->st_ntemp;++i)
                        (x->p)->st_temp[i] = input_temp[i];

	// structure for restart
	if((x->p)->st_restart>-1)
	(x->p)->st_st_restart = AlloRestart(NTEMPMAX,(x->p)->st_nbin,NRESTARTS);

        // Start from highest temperature
         (x->p)->st_itemp = 0;

        // Reset counters
	 (x->p)->st_count_st = 0;
        (x->p)->st_count_adj = 0;
        (x->p)->st_count_print = 0;
        (x->p)->st_count_printt = 0;
        (x->p)->st_iter = 0;
        (x->p)->st_failure = 0;



}


	#endif	




	return x;
}


#ifdef STEMPERING
void ResetStStuff(struct s_mc_parms *x,char *fname){
	
	int i,r;
        double input_temp[NTEMPMAX],input_g[NTEMPMAX],dumb;
        char aux[500];
	FILE *fp;
        x->p = (struct st_stuff *) calloc(1,sizeof(struct st_stuff));
	

	strcpy((x->p)->st_nftout,"temperatures.dat");
        strcpy((x->p)->st_nfdos,"dos.dat");
        strcpy((x->p)->st_nfthe,"");
        strcpy((x->p)->st_nfdumb,"");
        strcpy((x->p)->st_nfdumb2,"");
        strcpy((x->p)->st_nfhisto,"");
        strcpy((x->p)->st_anneal,"");
        strcpy((x->p)->st_nfthe,"thermdodyn.dat");
        strcpy((x->p)->st_nftout,"temperatures.dat");
        strcpy((x->p)->st_nfdumb,"dumb.dat");
        strcpy((x->p)->st_pdbnf,"harvest.pdb");
	
	(x->p)->st_nprint = 1;
        (x->p)->st_k = 1.;
        (x->p)->st_p_new = 1.;          // >0 means not using it
        (x->p)->st_ntempmax = 30;
        (x->p)->st_ntemp = 1;
        (x->p)->st_debug = 0;
        (x->p)->st_pthresh = 0;
        (x->p)->st_nstep_adj = 100000;
        (x->p)->st_nprintt = 500000;
        (x->p)->st_keepall = 0;
        (x->p)->st_paranoid = 0;
        (x->p)->st_oldh = NULL;
        (x->p)->st_npre = 0;
        (x->p)->st_hthresh = 0.70;
        (x->p)->st_restart = -1;
        (x->p)->st_binthresh = 0;
        (x->p)->st_tonlyadd = 0;
        (x->p)->st_nkeepold = 0;
        (x->p)->st_sum = 0;
        (x->p)->st_removet = 99;
        (x->p)->st_tstop=0;
        (x->p)->st_tnorm=0;
        (x->p)->st_noadjust = 0;
        (x->p)->st_nfail1=0;
        (x->p)->st_nfail2=20;
        (x->p)->st_phthresh = 0.1;
        (x->p)->st_ignoreb=0;
        (x->p)->st_deltat=0;
        (x->p)->st_gmethod=0;
        (x->p)->st_ttarget = 0;
        (x->p)->st_ttarget_harvest = 0;
        (x->p)->st_printpdb=1000;

	fp = fopen(fname,"r");
	if (!fp) Error("Cannot open parameter file");

	while(fgets(aux,500,fp)!=NULL)
	{

	if (!strncmp(aux,"st_method",9))
        if ( !sscanf(aux,"st_method %14s",(x->p)->st_method) ) FatalError("Cannot read method in inputfile");

       if (!strncmp(aux,"st_anneal",9))
         if ( !sscanf(aux,"st_anneal %14s",(x->p)->st_anneal) ) FatalError("Cannot read anneal in inputfile");

       if (!strncmp(aux,"st_ntmax",8))
        if ( !sscanf(aux,"st_ntmax %d",&(x->p)->st_ntempmax) ) FatalError("Cannot read ntmax in inputfile");

       if (!strncmp(aux,"st_nstep",8))
         if ( !sscanf(aux,"st_nstep %d",&(x->p)->st_nstep) ) FatalError("Cannot read nstep in inputfile");

       if (!strncmp(aux,"st_preamble",11))
          if ( !sscanf(aux,"st_preamble %d",&(x->p)->st_npre) ) FatalError("Cannot read nstep in inputfile");

       if (!strncmp(aux,"st_nsadj",8))
         if ( !sscanf(aux,"st_nsadj %d",&(x->p)->st_nstep_adj) ) FatalError("Cannot read nsadj in inputfile");

       if (!strncmp(aux,"st_nprint",9))
         if ( !sscanf(aux,"st_nprint %d",&(x->p)->st_nprint) ) FatalError("Cannot read nprint in inputfile");

        if (!strncmp(aux,"st_printpdb",11))
         if ( !sscanf(aux,"st_printpdb %d",&(x->p)->st_printpdb) ) FatalError("Cannot read printpdb in inputfile");

       if (!strncmp(aux,"st_nprntt",9))
          if ( !sscanf(aux,"st_nprntt %d",&(x->p)->st_nprintt) ) FatalError("Cannot read nprntt in inputfile");

       if (!strncmp(aux,"st_ntemp",8))
         if ( !sscanf(aux,"st_ntemp %d",&(x->p)->st_ntemp) ) FatalError("Cannot read ntemp in inputfile");

       if (!strncmp(aux,"st_debug",8))
          if ( !sscanf(aux,"st_debug %d",&(x->p)->st_debug) ) FatalError("Cannot read debug in inputfile");

	 if (!strncmp(aux,"st_temperatures",15))
       {
           if ((x->p)->st_ntemp == 0) FatalError("You must specify ntemp before listing the temperatures");
           if ((x->p)->st_ntemp > NTEMPMAX) FatalError("st_ntemp larger than NTEMPMAX");
           for (i=0;i<(x->p)->st_ntemp;++i)
           {
                   r = fscanf(fp,"%lf %lf",&input_temp[i],&dumb);
                   if (r==2) input_g[i] = dumb;
                   else if (r==1) input_g[i] = 0.;
                   else FatalError("Cannot read temperature in inputfile");
           }
       }

       if (!strncmp(aux,"st_emin",7))
         if ( !sscanf(aux,"st_emin %lf",&(x->p)->st_emin) ) FatalError("Cannot read emin in inputfile");

       if (!strncmp(aux,"st_emax",7))
          if ( !sscanf(aux,"st_emax %lf",&(x->p)->st_emax) ) FatalError("Cannot read emax in inputfile");

       if (!strncmp(aux,"st_ebin",7))
          if ( !sscanf(aux,"st_ebin %lf",&(x->p)->st_ebin) ) FatalError("Cannot read bin in inputfile");

       if (!strncmp(aux,"st_tfile",8))
          if ( !sscanf(aux,"st_tfile %49s",(x->p)->st_nftout) ) FatalError("Cannot read tfile in inputfile");

       if (!strncmp(aux,"st_thefile",10))
          if ( !sscanf(aux,"st_thefile %49s",(x->p)->st_nfthe) ) FatalError("Cannot read thefile in inputfile");

       if (!strncmp(aux,"st_dosfile",10))
          if ( !sscanf(aux,"st_dosfile %49s",(x->p)->st_nfdos) ) FatalError("Cannot read dosfile in inputfile");

       if (!strncmp(aux,"st_histofile",12))
           if ( !sscanf(aux,"st_histofile %49s",(x->p)->st_nfhisto) ) FatalError("Cannot read histofile in inputfile");

       if (!strncmp(aux,"st_dumbfile",11))
          if ( !sscanf(aux,"st_dumbfile %49s",(x->p)->st_nfdumb) ) FatalError("Cannot read dumbfile in inputfile");

       if (!strncmp(aux,"st_currentdumbfile",18))
          if ( !sscanf(aux,"st_currentdumbfile %49s",(x->p)->st_nfdumb2) ) FatalError("Cannot read currentdumbfile in inputfile");

       if (!strncmp(aux,"st_k_new",8))
           if ( !sscanf(aux,"st_k_new %lf",&(x->p)->st_k) ) FatalError("Cannot read k_new in inputfile");

       if (!strncmp(aux,"st_lpthresh",11))
           if ( !sscanf(aux,"st_lpthresh %lf",&(x->p)->st_pthresh) ) FatalError("Cannot read lpthresh in inputfile");

 if (!strncmp(aux,"st_hthresh",10))
                 if ( !sscanf(aux,"st_hthresh %lf",&(x->p)->st_hthresh) ) FatalError("Cannot read hthresh in inputfile");

       if (!strncmp(aux,"st_keepall",10)) (x->p)->st_keepall = 1;

       if (!strncmp(aux,"st_paranoid",11)) (x->p)->st_paranoid = 1;

       if (!strncmp(aux,"st_restart",10))
           if ( !sscanf(aux,"st_restart %d",&(x->p)->st_restart) ) FatalError("Cannot read restart in inputfile");

       if (!strncmp(aux,"st_lp_new",9))
           if ( !sscanf(aux,"st_lp_new %lf",&(x->p)->st_p_new) ) FatalError("Cannot read lp_new in inputfile");

       if (!strncmp(aux,"st_t_only_add",13))
                 if ( !sscanf(aux,"st_t_only_add %lf",&(x->p)->st_tonlyadd) ) FatalError("Cannot read t_only_add in inputfile");

       if (!strncmp(aux,"st_binthresh",12))
                        if ( !sscanf(aux,"st_binthresh %lf",&(x->p)->st_binthresh) ) FatalError("Cannot read binthresh in inputfile");

       if (!strncmp(aux,"st_nkeepold",11))
           if ( !sscanf(aux,"st_nkeepold %d",&(x->p)->st_nkeepold) ) FatalError("Cannot read nkeepold in inputfile");

       if (!strncmp(aux,"st_sumoldhisto",14))
           if ( !sscanf(aux,"st_sumoldhisto %d",&(x->p)->st_sum) ) FatalError("Cannot read sumoldhisto in inputfile");

       if (!strncmp(aux,"st_removet",10))
           if ( !sscanf(aux,"st_removet %d",&(x->p)->st_removet) ) FatalError("Cannot read removet in inputfile");

       if (!strncmp(aux,"st_tstop",8))
           if ( !sscanf(aux,"st_tstop %lf",&(x->p)->st_tstop) ) FatalError("Cannot read tstop in inputfile");


 if (!strncmp(aux,"st_ttarget",10))
           if ( !sscanf(aux,"st_ttarget %lf",&(x->p)->st_ttarget) ) FatalError("Cannot read ttarget in inputfile");

       if (!strncmp(aux,"st_tnorm",8))
           if ( !sscanf(aux,"st_tnorm %lf",&(x->p)->st_tnorm) ) FatalError("Cannot read tnorm in inputfile");

        if (!strncmp(aux,"st_nfail1",9))
           if ( !sscanf(aux,"st_nfail1 %d",&(x->p)->st_nfail1) ) FatalError("Cannot read nfail1 in inputfile");

        if (!strncmp(aux,"st_nfail2",9))
           if ( !sscanf(aux,"st_nfail2 %d",&(x->p)->st_nfail2) ) FatalError("Cannot read nfail2 in inputfile");

        if (!strncmp(aux,"st_phthresh",11))
               if ( !sscanf(aux,"st_phthresh %lf",&(x->p)->st_phthresh) ) FatalError("Cannot read phthresh in inputfile");

        if (!strncmp(aux,"st_ignoreb",10))
                if ( !sscanf(aux,"st_ignoreb %d",&(x->p)->st_ignoreb) ) FatalError("Cannot read ignoreb in inputfile");

        if (!strncmp(aux,"st_deltat",9))
                if ( !sscanf(aux,"st_deltat %lf",&(x->p)->st_deltat) ) FatalError("Cannot read deltat in inputfile");
        if (!strncmp(aux,"st_gmethod",10))
                if ( sscanf(aux,"st_gmethod %d",&(x->p)->st_gmethod)!=1 || (x->p)->st_gmethod<0 || (x->p)->st_gmethod>1 ) FatalError("st_gmethod must be 0 (free energy) or 1 (average energy)");
        if (!strncmp(aux,"st_pdbnf",8))
                if ( !sscanf(aux,"st_pdbnf %499s",(x->p)->st_pdbnf) ) FatalError("Cannot read pdbnf in inputfile");


    

        if (!strcmp((x->p)->st_anneal,"sigma")) (x->p)->st_p_new = 0;
        else if (!strcmp((x->p)->st_anneal,"prob"))     (x->p)->st_k = 0;
	}

	if (x->stempering){
	// (st_restart only writes RESTART_ST, as the manual says: it also read it here, failing at the first run and
	//  overwriting the temperatures at the following ones; a simulation is restarted from the checkpoint)

        if ((x->p)->st_debug>0)
        {
                fprintf(stderr,"\n************************************\n");
                fprintf(stderr,"* SIMULATED TEMPERING              *\n");
                fprintf(stderr,"************************************\n\n");
                fflush(stderr);

                if (!strcmp((x->p)->st_method,"stempering") || !strcmp((x->p)->st_method,"adaptive"))
                        fprintf(stderr,"method =\t%s\n",(x->p)->st_method);
                else FatalError("Method not known");
                fprintf(stderr,"ntempmax = \t%d\n",(x->p)->st_ntempmax);
                fprintf(stderr,"ntemp = \t%d\n",(x->p)->st_ntemp);
                fprintf(stderr,"temperatures:\n");
                for (i=0;i<(x->p)->st_ntemp;++i)
                        fprintf(stderr,"T[%d] = %lf\n",i,input_temp[i]);
                fprintf(stderr,"weights:\n");
                for (i=0;i<(x->p)->st_ntemp;++i)
                        fprintf(stderr,"g[%d] = %lf\n",i,input_g[i]);
                fprintf(stderr,"nstep = \t%d\n",(x->p)->st_nstep);
                if (!strcmp((x->p)->st_method,"adaptive"))
                                fprintf(stderr,"nsadj = \t%d\n",(x->p)->st_nstep_adj);
                if ((x->p)->st_npre>0) fprintf(stderr,"preamble = \t%d\n",(x->p)->st_npre);
                fprintf(stderr,"nprint = \t%d\n",(x->p)->st_nprint);
                fprintf(stderr,"nprintt = \t%d\n",(x->p)->st_nprintt);
                fprintf(stderr,"debug = \t%d\n",(x->p)->st_debug);
                fprintf(stderr,"emin = \t\t%lf\n",(x->p)->st_emin);
                fprintf(stderr,"emax = \t\t%lf\n",(x->p)->st_emax);
                fprintf(stderr,"ebin = \t\t%lf\n",(x->p)->st_ebin);
                fprintf(stderr,"nbin = \t\t%d\n",(int)(((x->p)->st_emax-(x->p)->st_emin)/(x->p)->st_ebin));
                fprintf(stderr,"binthresh = \t%lf\n",(x->p)->st_binthresh);
                fprintf(stderr,"phthresh = \t%lf\n",(x->p)->st_phthresh);
                if ((x->p)->st_tstop>0) fprintf(stderr,"tstop = \t\t%lf\n",(x->p)->st_tstop);
                if ((x->p)->st_tnorm>0) fprintf(stderr,"tnorm = \t\t%lf\n",(x->p)->st_tnorm);

                if (!strcmp((x->p)->st_anneal,"sigma"))
                {
                        fprintf(stderr,"Anneal = \tproportionally to energy stdev\n");
                        fprintf(stderr,"k_new = \t%lf\n",(x->p)->st_k);
                }


	else if (!strcmp((x->p)->st_anneal,"prob"))
                {
                        fprintf(stderr,"Anneal = \tsetting wished exchange probability\n");
                        fprintf(stderr,"p_new = \t%lf\n",(x->p)->st_p_new);
                }
                else
                        fprintf(stderr,"Anneal = \tnone (fixed range of temperatures\n");

                if ((x->p)->st_removet>0)
                {
                        if ((x->p)->st_pthresh<0)
                                fprintf(stderr,"lpthresh = \t%lf (to reduce the number of temperatures)\n",(x->p)->st_pthresh);
                        else if ((x->p)->st_pthresh>8)
                                fprintf(stderr,"lpthresh = automatically calculated\n");
                        fprintf(stderr,"removet = \t%d\n",(x->p)->st_removet);
                }
                fprintf(stderr,"hthresh = \t%lf (to keep a histogram)\n",(x->p)->st_hthresh);

                if ((x->p)->st_keepall==1 && (x->p)->st_nkeepold==0) fprintf(stderr,"Calculate g(E) from all past history\n");
                else if ((x->p)->st_keepall==1) fprintf(stderr,"Calculate g(E) from last %d histograms\n",(x->p)->st_nkeepold);
                if ((x->p)->st_keepall==1 && (x->p)->st_sum==1) fprintf(stderr,"Sum together histograms with same temperature\n");
                if ((x->p)->st_keepall==1 && (x->p)->st_sum==2) fprintf(stderr,"Delete histograms with same temperature than newer\n");

                if ((x->p)->st_paranoid==1) fprintf(stderr,"Be paranoid\n");
                if ((x->p)->st_tonlyadd>0) fprintf(stderr,"Below T=%lf, only add temperatures\n",(x->p)->st_tonlyadd);
                if (strcmp((x->p)->st_nfhisto,"")) fprintf(stderr,"Write histograms to %s\n",(x->p)->st_nfhisto);
        }

        // Check the allocation dimensions

        if (NHISTOMAX>NTEMPMAX) FatalError("NHISTOMAX should be smaller than NTEMPMAX");
        if ((x->p)->st_ntempmax>NTEMPMAX) FatalError("ntmax should be smaller than NTEMPMAX");
        if ((x->p)->st_ntempmax>NHISTOMAX) FatalError("st_ntmax cannot exceed 150 (NHISTOMAX)");
        if ((x->p)->st_ntemp>(x->p)->st_ntempmax) FatalError("ntemp should be smaller than ntmax");

        // Initialize common stuff
        (x->p)->st_ftout = fopen((x->p)->st_nftout,"a");			// the runs after the first continue the file
        if ((x->p)->st_ftout==NULL) FatalError("Error opening 'tfile' for writing");
        (x->p)->st_f = NULL;
        (x->p)->st_nbin = (int) (((x->p)->st_emax-(x->p)->st_emin)/(x->p)->st_ebin) + 1;
        
	(x->p)->st_h = AlloDoubleMat((x->p)->st_ntempmax,(x->p)->st_nbin);
        (x->p)->st_binok = AlloInt((x->p)->st_nbin);
        (x->p)->st_htmp = AlloDoubleMat(NHISTOMAX,(x->p)->st_nbin);
    fprintf(stderr,"allocate htmp %dx%d\n",NHISTOMAX,(x->p)->st_nbin);

        (x->p)->st_out = AlloDoubleMat(4,NTBIN);
        (x->p)->st_boltzp = AlloDoubleMat(NHISTOMAX,(x->p)->st_nbin);

        // Initialize standard simulated tempering
        if (!strcmp((x->p)->st_method,"stempering"))
        {
                if ((x->p)->st_ntemp<2) FatalError("You need more than two tempering to make a stempering");
                (x->p)->st_nm = 1;
                (x->p)->st_temp = AlloDouble((x->p)->st_ntemp);
                (x->p)->st_nalloc = (x->p)->st_ntemp;
                (x->p)->st_g = AlloDouble((x->p)->st_ntemp);
                (x->p)->st_prob_down = AlloDouble((x->p)->st_ntemp);
                (x->p)->st_prob_up = AlloDouble((x->p)->st_ntemp);
                (x->p)->st_counts = AlloInt((x->p)->st_ntemp);

                for (i=0;i<(x->p)->st_ntemp;++i)
                {
                        (x->p)->st_temp[i] = input_temp[i];
                        (x->p)->st_g[i] = input_g[i];
                }
        }

        // Initialize adaptive simulated tempering
         else if (!strcmp((x->p)->st_method,"adaptive"))
        {
                (x->p)->st_nm = 2;
                (x->p)->st_temp = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_nalloc = (x->p)->st_ntempmax;
                (x->p)->st_g = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_prob_down = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_prob_up = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_counts = AlloInt((x->p)->st_ntempmax);
                (x->p)->st_f = AlloDouble((x->p)->st_ntempmax > NHISTOMAX ? (x->p)->st_ntempmax : NHISTOMAX);		// also f of the pile of old histograms
                (x->p)->st_reliable_lg = AlloDouble((x->p)->st_nbin);
                (x->p)->st_current_lg = AlloDouble((x->p)->st_nbin);
                (x->p)->st_reliable_t = AlloDouble((x->p)->st_ntempmax);
                (x->p)->st_reliable_g = AlloDouble((x->p)->st_ntempmax);

                for (i=0;i<(x->p)->st_ntemp;++i)
                        (x->p)->st_g[i] = input_g[i];

                if ((x->p)->st_keepall==1)
                {
                        (x->p)->st_oldh = AlloDoubleMat(NHISTOMAX,(x->p)->st_nbin);
                        (x->p)->st_oldt = AlloDouble(NHISTOMAX);
                        (x->p)->st_oldt_iter = AlloInt(NHISTOMAX);
                        (x->p)->st_noldt = 0;

                        if ((x->p)->st_debug>0) fprintf(stderr,"Allocate memory to keep all histograms up to %d.\n",NHISTOMAX);
                }

                //(x->p)->st_fpacc = fopen("accept.dat","w");
                //if (!(x->p)->st_fpacc) FatalError("cannot open accetp.dat");

        }

        for (i=0;i<(x->p)->st_ntemp;++i)
                        (x->p)->st_temp[i] = input_temp[i];

	// structure for restart
	if((x->p)->st_restart>-1)
	(x->p)->st_st_restart = AlloRestart(NTEMPMAX,(x->p)->st_nbin,NRESTARTS);

        // Start from highest temperature
         (x->p)->st_itemp = 0;

        // Reset counters
	 (x->p)->st_count_st = 0;
        (x->p)->st_count_adj = 0;
        (x->p)->st_count_print = 0;
        (x->p)->st_count_printt = 0;
        (x->p)->st_iter = 0;
        (x->p)->st_failure = 0;


	}
}
#endif
/********************************************************************
 Parse input file to obtain parameters (D=decimal, F=double, S=string, N=standalone)
 ********************************************************************/
// keyword at the beginning of a line of the parameter file: the whole word ("nstep" is not in "nstep_exchange")
static int KeyMatch(const char *s, const char *key)
{
	size_t l = strlen(key);

	if (strncmp(s,key,l) || (s[l] && s[l]!=' ' && s[l]!='\t' && s[l]!='\n' && s[l]!='\r')) return 0;
	par_known = 1;
	return 1;
}

// integer value after the keyword: nothing but blanks may follow it ("1e6" would be read as 1)
static long long ParInteger(char *s, const char *key, int nonneg)
{
	char *c = s, *end;
	long long v;

	while (*c && *c!=' ' && *c!='\t' && *c!='\n' && *c!='\r') c++;		// skip the keyword
	errno = 0;
	v = strtoll(c,&end,10);
	if (end==c || errno || (*end && *end!=' ' && *end!='\t' && *end!='\n' && *end!='\r') || (nonneg && v<0))
	{
		fprintf(stderr,"ERROR: %s needs %s integer (not in exponential or decimal form) in parameter file:\n%s\n",key,nonneg ? "a non-negative" : "an",s);
		exit(1);
	}
	return v;
}

void ReadParD(char *s, const char *key, int *par)
{
	if (KeyMatch(s,key))
	{
		long long v = ParInteger(s,key,0);
		if (v > 2147483647LL || v < -2147483647LL) { fprintf(stderr,"ERROR: %s too large in parameter file\n",key); exit(1); }
		*par = (int) v;
		fprintf(stderr,"- %s  \t\t%d\n",key,*par);
	}

}

void ReadParLLU(char *s, const char *key, unsigned long long *par)
{
	if (KeyMatch(s,key))
	{
		*par = (unsigned long long) ParInteger(s,key,1);
		fprintf(stderr,"- %s  \t\t%llu\n",key,*par);
	}

}


void ReadParL(char *s, const char *key, long *par)
{
	if (KeyMatch(s,key))
	{
		*par = (long) ParInteger(s,key,0);
		fprintf(stderr,"- %s \t\t%ld\n",key,*par);
	}

}

void ReadParF(char *s, const char *key, double *par)
{
	int r;
	if (KeyMatch(s,key))
	{
		r = sscanf(s,"%*s %lf",par);
		if (r<1) { fprintf(stderr,"ERROR: Cannot read %s in parameter file\n",key); exit(1); }
		fprintf(stderr,"- %s \t\t%lf\n",key,*par);
	}
}

void ReadParSn(char *s, const char *key, char *par, size_t size)
{
	int r;
	char buf[1000];
	if (KeyMatch(s,key))
	{
		r = sscanf(s,"%*s %999s",buf);
		if (r<1) { fprintf(stderr,"ERROR: Cannot read %s in parameter file\n",key); exit(1); }
		if (strlen(buf) >= size) { fprintf(stderr,"ERROR: value of %s longer than %zu characters\n",key,size-1); exit(1); }
		strcpy(par,buf);
		fprintf(stderr,"- %s \t\t%s\n",key,par);
	}
}

void ReadParN(char *s, const char *key, int *par)
{
	int v;
	if (KeyMatch(s,key))
	{
		// a flag is switched on by its keyword alone; "key 0" switches it off
		if (sscanf(s,"%*s %d",&v)==1 && v==0) *par=0;
		else *par=1;
		fprintf(stderr,"- %s %s\n",key,(*par)?"":"(off)");
	}
}

/********************************************************************
 Read data for potential from file
	 warning: if pairs is read before global, it overrides it
 ********************************************************************/
int ReadPotential(char *fname, struct s_potential *u, struct s_mc_parms *parms, int na, int ntype)
{
	int i,j,k=0,nskip=0,chapt=0,ab,dihtype,iaa,dih0,idtype;
	double e,r,r0,k0,d1,d3,d01,d03,kr_splice,pa,pb,sigma,h_value;//r0vec[ntype];
	char aux[500],keyword[100],ccc,c_ab,c_dihtype;
	FILE *fp;
	int hfields_read=0;
	u->splice = 0;
	u->g_r0hard = 0;
	u->g_dihe=-1.;
	u->dih_periodic = 0;
	u->dih_tabled = 0;
	u->splice=0;
	u->dih_ram=0;
	u->e_dihram=1;


	//for (j=0;j<ntype;++j) r0vec[j]=-1;

	fprintf(parms->flog,"Read potential from %s\n",fname);

	fp = fopen(fname,"r");
	if (!fp) Error("Cannot open potential file");

	while(fgets(aux,500,fp)!=NULL)
	{
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"pairs") ) chapt = 1;
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"global") ) chapt = 4;
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"angles") )
	    	{ 
			chapt = 2;
			if (parms->noangpot) 
			{ 
				fprintf(stderr,"WARNING: you defined noangpot in par file, but pot file contains angular potential (ignoring latter)\n"); 
				chapt=0; 
			}
		}
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"dihedrals") )
	    	{ 
			chapt = 3;
			if (parms->nodihpot) 
			{ 
				fprintf(stderr,"WARNING: you defined nodihpot in par file, but pot file contains dihedral potential (ignoring latter)\n"); 
				chapt=0; 
			}
		}
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"comments") ) chapt=5;
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"dihedral_table") )
		{
			chapt = 7;
			if (parms->nodihpot) 
			{ 
				fprintf(stderr,"WARNING: you defined nodihpot in par file, but pot file contains dihedral potential (ignoring latter)\n"); 
				chapt=0; 
			}
		}
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"dihedral_weight") )
	    	{ 
			chapt = 6;
			if (parms->nodihpot) 
			{ 
				fprintf(stderr,"WARNING: you defined nodihpot in par file, but pot file contains dihedral potential (ignoring latter)\n"); 
				chapt=0; 
			}
		}
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"hydrogen_bonds") )
		{
			chapt = 8;
			if (!parms->hb)
			{
				fprintf(stderr,"WARNING: the pot file contains hydrogen bonds, but hb is not in the par file (ignoring them)\n");
				chapt = 0;
			}
		}
 	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"Ramachandran_Dihedrals") )
	    	{ 
			chapt = 9;
			if (parms->nodihpot) 
			{ 
				fprintf(stderr,"WARNING: you defined nodihpot in par file, but pot file contains dihedral potential (ignoring latter)\n"); 
				chapt=0; 
			}
		}
	    if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"Alfa/Beta_propensity") )
	    	{ 
			chapt = 10;
			if (parms->nodihpot) 
			{ 
				fprintf(stderr,"WARNING: you defined nodihpot in par file, but pot file contains dihedral potential (ignoring latter)\n"); 
				chapt=0; 
			}
		}
		
		if ( FindKeyword(aux,keyword)==1 && !strcmp(keyword,"hfields") )
		{
			chapt = 11;
			hfields_read = 1;
			if (parms->nohfields)
			{
				fprintf(stderr,"WARNING: you defined nohfields in par file, but pot file contains h_fields potential (ignoring latter)\n");
				chapt=0;
			}
		}

		// a chapter that is not one of the above would be read as lines of the previous one
		{
			static const char *known[] = {"pairs","global","angles","dihedrals","comments","dihedral_table","dihedral_weight",
							"hydrogen_bonds","Ramachandran_Dihedrals","Alfa/Beta_propensity","hfields",NULL};
			const char *c = aux;
			int q,found=0;

			while (*c==' ' || *c=='\t') c++;
			if (*c=='[' && FindKeyword(aux,keyword)==1)
			{
				for (q=0;known[q];++q) if (!strcmp(keyword,known[q])) found = 1;
				if (!found && chapt!=5)				// (anything can be among the comments)
				{
					fprintf(stderr,"Unknown chapter [ %s ] in the potential file\n",keyword);
					Error("Unknown chapter in the potential file");
				}
			}
		}
	 
	    /////////////////////////
	    // read pairs interaction
	    /////////////////////////
	    if (chapt==1)
	    {
	    	if (sscanf(aux,"%d %d %lf %lf %lf",&i,&j,&e,&r,&r0)==5)
	    	{
				if (i<0 || j<0) { fprintf(stderr,"* ERROR: found atomtype %d in ReadPotential\n",i<0?i:j); exit(1); }
				if (i>ntype-1 || j>ntype-1) { ++nskip; continue; }	// a type that no atom of the polymer has (e.g. a general potential)
				(u->e)[i][j] = e;
				(u->r_2)[i][j] = r*r;
				(u->r0_2)[i][j] = r0*r0;
				(u->e)[j][i] = e;				// if the whole matrix is completely defined, these are useless
				(u->r_2)[j][i] = r*r;
				(u->r0_2)[j][i] = r0*r0;
				++k;
		}
	    }

	    /////////////////////////
	    // read angular potential
	    /////////////////////////
	    if (chapt==2)
	    {
		
	    	if (sscanf(aux,"%d %lf %lf",&i,&k0,&r0)==3)
	    	{

			if (i<0 || i>na-1) { fprintf(stderr,"* ERROR: found atom %d in ReadPotential where natom=%d\n",i,na); exit(1); }
	    		(u->e_ang)[i] = k0;
	    		(u->ang0)[i] = r0;
	    	}
	    }

	    //////////////////////////
	    // read dihedral potential
	    //////////////////////////
	    if (chapt==3)
	    {
	    	if (sscanf(aux,"%d %lf %lf %lf %lf",&i,&d1,&d01,&d3,&d03)==5)
	    	{
			
				if (i<0 || i>na-1) { fprintf(stderr,"* ERROR: found atom %d in ReadPotential where natom=%d\n",i,na); exit(1); }
	    		(u->e_dih1)[i] = d1;
	    		(u->dih01)[i] = d01;
	    		(u->e_dih3)[i] = d3;
	    		(u->dih03)[i] = d03;
	    	}
	    	u->dih_periodic = 1;
	    }

	    ///////////////////////////
	    // read global interactions
	    ///////////////////////////
	    if (chapt==4)
	    {
	    	// hardcore
	    	if (sscanf(aux,"hardcore %lf",&(u->g_r0hard))==1)
	    	{
	    		for (i=0;i<ntype;++i)
	    			for(j=0;j<ntype;++j)
	    				/*if (i != j )*/ (u->r0_2)[j][i] = u->g_r0hard * u->g_r0hard;
	    		fprintf(parms->flog,"Global hardcore = %lf\n",u->g_r0hard);
	    	}

	    	// imin
	    	if (sscanf(aux,"imin %d",&i)==1)
	    	{
	    		u->g_imin = i;
	    		fprintf(parms->flog,"Global imin = %d\n",u->g_imin);
	    	}

	    	// non go dihedrals (tabled dih)
	    	if (sscanf(aux,"e_dih %lf",&e)==1)		//strength of dih potential
	    	{
	    		u->g_dihe = e;
	    		fprintf(parms->flog,"Energy tabled dih = %lf\n",u->g_dihe);
	    	}

	    	if (sscanf(aux,"g_dihbin %lf",&e)==1)		//bin that determines usage of dih table
	    	{
	    		u->g_dihbin = e;
	    		fprintf(parms->flog,"Bin tabled dih = %lf\n",u->g_dihbin);
			if(360./u->g_dihbin > (double)NDIHFMAX)Error("NDIHFMAX too small ");
	    	}

	    	// attractive well
	    	if (sscanf(aux,"homopolymeric %lf %lf",&(u->g_ehomo),&(u->g_rhomo))==2)
	    	{
	    		for (i=0;i<ntype;++i)
	    			for(j=0;j<ntype;++j)
	    				//if (i != j ) WHY?
	    				{
								(u->r_2)[j][i] = u->g_rhomo*u->g_rhomo;
								(u->e)[j][i] = u->g_ehomo;
	    				}
	    		fprintf(parms->flog,"Global homopolymeric interaction = %lf (r=%lf)\n",u->g_ehomo,u->g_rhomo);
	    	}

	    	// angular potential
	    	if (sscanf(aux,"angle %lf %lf",&(u->g_anglek),&(u->g_angle0))==2)
	    	{
	    	    if (!parms->noangpot) for (i=0;i<na;++i)
	    	    {
	    	    	(u->e_ang)[i] = u->g_anglek;
	    	    	(u->ang0)[i] = u->g_angle0;
	    	    }
	    	    fprintf(parms->flog,"Global angular potential: k=%lf ang0=%lf\n",u->g_anglek,u->g_angle0);
	    	}

	    	// dihedral potential
	    	if (sscanf(aux,"dihedral1 %lf %lf",&(u->g_dihk1),&(u->g_dih01))==2)
	    	{
	    		if (!parms->nodihpot) for (i=0;i<na;++i)
	    		{
	    			(u->e_dih1)[i] = u->g_dihk1;
	    	    	(u->dih01)[i] = u->g_dih01;
	    		}
	    		fprintf(parms->flog,"Global dihedral potential: k=%lf dih0=%lf n=1\n",u->g_dihk1,u->g_dih01);
	    	}
	    	if (sscanf(aux,"dihedral3 %lf %lf",&(u->g_dihk3),&(u->g_dih03))==2)
	    	{
	    		if (!parms->nodihpot) for (i=0;i<na;++i)
	    		{
	    			(u->e_dih3)[i] = u->g_dihk3;
	    			(u->dih03)[i] = u->g_dih03;
	    		}
	    		fprintf(parms->flog,"Global dihedral potential: k=%lf dih0=%lf n=3\n",u->g_dihk3,u->g_dih03);
	    	}

			// ramachandran dihedral
			if (sscanf(aux,"e_dihram %lf",&e)==1)
	    	{
				u->e_dihram = e;	    	
					fprintf(parms->flog,"Global energy ramachandran dihedral: e_dihram=%lf\n",u->e_dihram);
	    	}

	    	// splice well
	    	if (sscanf(aux,"splice %lf %lf",&kr_splice,&(u->ke_splice))==2)
	    		{
	    			u->splice = 1;
		    		u->kr2_splice = kr_splice * kr_splice;
		    		fprintf(parms->flog,"Splice energy well into two parts (kr=%lf ke=%lf)\n",kr_splice,u->ke_splice);
		    		fprintf(stderr,"Splice energy well into two parts (kr=%lf ke=%lf)\n",kr_splice,u->ke_splice);
		    		if (kr_splice>=1) Error("kr_splice > 1");
		    		if (u->ke_splice>=1) fprintf(stderr,"WARNING: ke_splice > 1 sounds strange....\n");
	    		}

	    	// box
	    	if (sscanf(aux,"boxtype %c",&(u->boxtype))) fprintf(stderr,"Molecules in a box of type %c\n",u->boxtype);
	    	if (sscanf(aux,"boxsize %lf",&(u->boxsize)))
		{
			 fprintf(stderr,"Size of the box is %lf",u->boxsize);
			//set boxsize=boxsize/2 (see EnergyBox in Potential.c)
	 		u->boxsize=(u->boxsize/2.);
	
		}
	    }


	    ///////////////
	    //read comments
	    ///////////////
	    if(chapt==5)
	    {
	    	fprintf(stderr,"%s",aux);
	    }

	    ///////////////////////
	    // read dihedral tables
	    ///////////////////////
	    if (chapt==6)
	    {
	    	if (sscanf(aux,"%d %lf %lf %d",&i,&d1,&d3,&j)==4)   //last int is 0 if phi (ia CA) and 1 if psi (ia C)
	    	{
	    				if (i<0 || i>na-1) { fprintf(stderr,"* ERROR: found atom %d in ReadPotential where natom=%d\n",i,na); exit(1); }
	    	    		(u->dih_pa)[i] = d1;
	    	    		(u->dih_pb)[i] = d3;
	    	    		(u->dih_which)[i] = j;
	    	}
	    	u->dih_tabled = 1;
	    }

	    if (chapt==7)
	    {
	    	if (sscanf(aux,"%d %lf %lf %lf %lf",&i,&d1,&d3,&d01,&d03)==5)		//phi alpha..
	    	{
				if (i<0 || i>=NDIHFMAX) Error("Dihedral table index out of range (NDIHFMAX too small?)");
	    	    		(u->dih_f_phi_a)[i] = d1;
	    	    		(u->dih_f_phi_b)[i] = d3;
	    	    		(u->dih_f_psi_a)[i] = d01;
	    	    		(u->dih_f_psi_b)[i] = d03;

	    	}
	    }

	    ///////////////////////
	    // hydrogen bonds
	    ///////////////////////
	    if (chapt==8)
	    {
	    	if (sscanf(aux,"%d %c %d",&i,&ccc,&j)==3)
	    	{
				if (i<0 || i>na-1 || j<0 || j>na-1) { fprintf(stderr,"* ERROR: found hydrogen bond of atoms %d %d in ReadPotential where natom=%d\n",i,j,na); exit(1); }
	    		if (ccc=='d') { (u->hb)[i]=1; }
	    		if (ccc=='a') { (u->hb)[i]=2; }
	    		u->hb_iam[i] = j;
	    	}
	    }
	    
	    /////////////////////////////
	    // read ramachandran dihedral
	    /////////////////////////////
	    if (chapt==9)
	    {
            u->dih_ram = 1;
	    	if (sscanf(aux,"%c %c %lf %d",&c_ab,&c_dihtype,&sigma,&dih0)==4)
	    	{
                //int is 0  if ALPHA and 1 if BETA
                if (c_ab == 'a' ) ab = 0;
                else {
                    if (c_ab == 'b' ) ab = 1;
                    else Error("Wrong name for secondary structure in dihedral potential");
                }
                
                if (c_dihtype == 'f' ) dihtype = 0;
                else {
                    if (c_dihtype == 'p' ) dihtype = 1;
                    else Error("Wrong name for dihedral name in dihedral potential");
                }
                (u->sigma)[ab][dihtype] = sigma;
                (u->dih0)[ab][dihtype] = dih0;
	       	}
	    }
        
	    if (chapt==10)
	    {
            u->dih_ram = 1;
	    	if (sscanf(aux,"%d %lf %lf",&iaa,&pa,&pb)==3)
	    	{
				if (iaa<0 || iaa>=NAAMAX) Error("Amino acid index out of range in Alfa/Beta_propensity (NAAMAX)");
                (u->ab_propensity)[0][iaa] = pa;
				(u->ab_propensity)[1][iaa] = pb;
	    	}
	    }
		
		/////////////////////////////
		// read hfields
		/////////////////////////////
		if (chapt==11)
		{
			if (sscanf(aux,"%d %lf",&idtype,&h_value)==2)
			{
				if (idtype<0) Error("Negative atom type in hfields");
				if (idtype<ntype) (u->h_values)[idtype] = h_value;		// as in pairs, types not in the polymer are skipped
			}
		}
	}
	fclose(fp);

	// tabled dihedrals: the bin of the table and its energy scale must be given
	if (u->dih_tabled && !(u->g_dihbin > 0)) Error("[ dihedral_weight ] needs a positive g_dihbin in [ global ]");
	if (u->dih_tabled && 360./u->g_dihbin > (double)(NDIHFMAX-1)) Error("g_dihbin too small (NDIHFMAX bins)");
	if (u->dih_tabled && u->g_dihe == -1.) Error("[ dihedral_weight ] needs e_dih in [ global ]");

	// box: c=cubic and s=spherical walls (boxsize stored as half side/radius), p=periodic cube of side lbox
	if (u->boxtype!='n' && u->boxtype!='c' && u->boxtype!='s' && u->boxtype!='p') Error("boxtype must be c, s or p");
	if (u->boxtype!='n' && u->boxsize<=0) Error("boxsize must be defined for a box");
	if (u->boxtype=='p')
	{
		u->lbox = 2.*u->boxsize;
		fprintf(parms->flog,"Periodic boundary conditions in a cubic box of side %lf\n",u->lbox);
	}

	// without a [hfields] chapter all fields would be zero: switch them off
	if (!parms->nohfields && !hfields_read)
	{
		fprintf(parms->flog,"No [hfields] in potential file: H fields switched off\n");
		parms->nohfields = 1;
	}
	if (!parms->nohfields && parms->nosidechains)
		Error("H fields are defined on sidechain atom types: they cannot be used with nosidechain");

	if (k==0) fprintf(parms->flog,"WARNING: no pair interaction read in potential file.\n");
	else fprintf(parms->flog,"Read %d pair interaction in potential file\n",k);
	if (nskip) fprintf(parms->flog,"Ignored %d pair interactions of atom types that are not in the polymer (ntype=%d)\n",nskip,ntype);

	return k;
}

/****************************************************************************
 Read the file of the propensity alfa/beta
 *****************************************************************************/

void ReadPropensity(char *fname, struct s_potential *u)
{
	FILE *fp;
	fflush(stderr);
	fp = fopen(fname,"r");
	if (!fp) Error("Cannot open propensity file");
	fprintf(stderr,"Reading Propensity File....\n");
	
	int naa=0, i;
	char n[5], t[5], aux[500];
	float coil, alfa, beta;
	
	while(fgets(aux,500,fp)!=NULL)
	{
		if(sscanf(aux,"%d %4s %4s %f %f %f",&i,n,t,&coil,&alfa,&beta)==6)
		{
			if (naa>=NAAMAX) Error("Too many amino acids in propensity file (NAAMAX)");
			u->ab_propensity[0][naa]=u->dih_ka*alfa;
			u->ab_propensity[1][naa]=u->dih_kb*beta;
			naa++;
		}
	}
	fclose(fp);
	
	return;
}

/****************************************************************************
 Read the file of H fields obtained from CoCaInE
 *****************************************************************************/

void ReadHFields(char *fname, char *contstat, struct s_potential *u, struct s_polymer *polymer, int nchain, double hfs_alpha, double stdev, int ntypes)
{
	FILE *fp, *contfp;
	fp = fopen(fname,"r");
	if (!fp) Error("Cannot open H fields file");
	fprintf(stderr,"Reading H fields File....\n");
	
	
	int iaa, ncont, idtype=1; //idtype is equal to 1 because hfields is atomtype-based
	char aatype[10],aux[500];
	int maxcont[20],ncontread;
	const char* residuenames[] = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU",\
								"GLY","HIS","ILE","LEU","LYS","MET","PHE",\
								"PRO","SER","THR","TRP","TYR","VAL"};
	double hbar, htild, htot, frustr, ht_hmin, e_emin, Z_h, Z_e, T_t, tot, S_f;
	int i;
		
	// This is for CA atoms
	u->h_values[0] = 0.;
	
	// Read the rescaling factors
	contfp = fopen(contstat,"r");
	if (!contfp) Error("Cannot open contact statistics file");
	fprintf(stderr,"Reading contact statistics file....\n");
	
	// one line per residue type (in any order): name and maximum number of contacts
	for(i=0;i<20;++i) maxcont[i]=0;
	while(fscanf(contfp,"%9s %d",aatype,&ncontread)==2)
		for(i=0;i<20;++i)
			if (!strcmp(residuenames[i],aatype)) maxcont[i]=ncontread;
	for(i=0;i<20;++i)
		if (maxcont[i]<=0 && strcmp(residuenames[i],"GLY"))
		{
			fprintf(stderr,"Residue %s missing or with non-positive count in %s\n",residuenames[i],contstat);
			Error("Incomplete contact statistics file");
		}
	
	
	while(fgets(aux,500,fp)!=NULL)
	{
		// WITHOUT occupancy statistics (BE CAREFUL!!!!!!!)
		if((fscanf(fp,"%d %9s %lf %lf %lf %d %lf %lf %lf %lf %lf %lf %lf %lf",\
				   &iaa,aatype,&hbar,&htild,&htot,&ncont,&frustr,&ht_hmin, \
				   &e_emin,&Z_h,&Z_e,&T_t,&tot,&S_f)==14) )
		{
			if (strcmp(aatype,"type")){	// Ignore first row
				// ignore glicines
				if (strcmp("GLY",aatype))
				{
					for(i=0;i<20;++i)
					{
						if (!strcmp(residuenames[i],aatype))
						{
							if (idtype >= ntypes) Error("More residues in the H fields file than atom types (it needs one type per residue, as atomtypes go)");
							u->h_values[idtype] = htild/hfs_alpha/stdev/(double)maxcont[i]; // h/(alpha)
						}
					}
					idtype++;
				}
			}
		}
	}
	
	fclose(fp);
	fclose(contfp);
	
	return;
}

/********************************************************************
 Print single elements of the structures
 ********************************************************************/

void PrintVector(FILE *fp, char c[], struct vector x)
{
	fprintf(fp,"%s = ( %lf %lf %lf )\n",c,x.x,x.y,x.z);
}

void PrintAngles(FILE *fp, char c[], struct angles x)
{
	fprintf(fp,"%s = ( %lf %lf %lf )\n",c,x.ang,x.dih,x.r);
}

/********************************************************************
 Print structures (for debugging purposes)
 ********************************************************************/
void PrintStructure(struct s_polymer *p, int npol, FILE *fp, int shell)
{
	int i,j,k;//chk=0;

	for (i=0;i<npol;++i)
	{
		fprintf(fp,"Polymer %d\n",i);
		for (j=0;j<(p+i)->nback;++j)
		{
			fprintf(fp,"\tch=%d back=%d%s at=%d%s\n",i,j,(((p+i)->back)+j)->aa,(((p+i)->back)+j)->ia,(((p+i)->back)+j)->type);
			fprintf(fp,"\t  Contacts: (%d)\t",(((p+i)->back)+j)->ncontacts);
			for (k=0;k<(((p+i)->back)+j)->ncontacts;++k)
			{
				//chk=0;
				fprintf(fp,"%d(ch=%d e=%lf) ",*(((((p+i)->back)+j)->contacts)+k),*(((((p+i)->back)+j)->contacts_p)+k),*(((((p+i)->back)+j)->e)+k) );
				//for (l=0;l<(((p+ *(((((p+i)->back)+j)->contacts_p)+k) )->back)+ *(((((p+i)->back)+j)->contacts)+k) )->ncontacts;++l)
				// if ( *(((((p+ *(((((p+i)->back)+j)->contacts_p)+k) )->back)+ *(((((p+i)->back)+j)->contacts)+k) )->contacts)+l) == j) chk=1;
				//if (chk==0) fprintf(stderr,"\nWARNING: asymmetry between residues %d and %d\n",j,*(((((p+i)->back)+j)->contacts)+k));
			}
			fprintf(fp,"\n");
			if ((((p+i)->back)+j)->nside>0)
			{
				fprintf(fp,"\t  Sidechains (rot=%d): ",(((p+i)->back)+j)->irot);
				for (k=0;k<(((p+i)->back)+j)->nside;++k) fprintf(fp,"%d%s ",(((((p+i)->back)+j)->side)+k)->ia,
						(((((p+i)->back)+j)->side)+k)->type );
				fprintf(fp,"\n");
			}


		}
		fprintf(fp,"\tEtot=%lf\n",(p+i)->etot);
	}
}


/********************************************************************
 Print potential file
 ********************************************************************/
void PrintPotential(struct s_potential *u, char *eoutfile, int nat, int ntypes, int noangpot, int nodihpot, int hb, int nohfields)
{
	int i,j;
	char ccc=' ';
	FILE *fout;

	// open file
	if (strcmp(eoutfile,"stdout"))
	{
		fout = fopen(eoutfile,"w");
		if (!fout) Error("Cannot open file to write potential");
	}
	else fout = stdout;

	// print globals
	if (u->g_r0hard>0 || u->g_rhomo>0 || u->g_anglek || u->g_dihk1 || u->g_dihk3 || (u->splice>0) || u->g_imin || u->dih_ram || u->dih_tabled || u->boxtype!='n')
	{
		fprintf(fout,"[ global ]\n");
		if (u->g_r0hard>0) fprintf(fout,"hardcore %lf\n",u->g_r0hard);
		if (u->g_rhomo>0) fprintf(fout,"homopolymeric %lf %lf\n",u->g_ehomo,u->g_rhomo);
		if (u->g_anglek>0) fprintf(fout,"angle %lf %lf\n",u->g_anglek,u->g_angle0);
		if (u->g_dihk1>0) fprintf(fout,"dihedral1 %lf %lf\n",u->g_dihk1,u->g_dih01);
		if (u->g_dihk3>0) fprintf(fout,"dihedral3 %lf %lf\n",u->g_dihk3,u->g_dih03);
		if (u->splice>0) fprintf(fout,"splice %lf %lf \n",sqrt(u->kr2_splice),u->ke_splice);
		if (u->g_imin) fprintf(fout,"imin %d\n",u->g_imin);
		if (u->dih_ram) fprintf(fout,"e_dihram %lf\n",u->e_dihram);
		// non go dihedrals (tabled dih)
		if(u->dih_tabled)fprintf(fout,"e_dih %lf\n",u->g_dihe);		//strength of dih potential
		if(u->dih_tabled)fprintf(fout,"g_dihbin %lf\n",u->g_dihbin);//bin that determines usage of dih table
		if (u->boxtype !='n')
		{
			fprintf(fout,"boxtype %c\n",u->boxtype);
			fprintf(fout,"boxsize %lf\n",2.*u->boxsize);			// read back as full size
		}


		fprintf(fout,"\n");
	}

	// print pairs
	fprintf(fout,"[ pairs ]\n");

	for (i=0;i<ntypes;++i)
		for (j=i;j<ntypes;++j)
			if (u->e[i][j]<-EPSILON || u->e[i][j]>EPSILON || 	// also pairs with only their own hard core
				(u->r0_2[i][j]>0 && fabs(u->r0_2[i][j]-u->g_r0hard*u->g_r0hard)>EPSILON) ||
				(u->r_2[i][j]>0 && (u->g_rhomo>0 || u->e[i][j]!=0)))	// zero wells too with homopolymeric, which would give them its energy
			{
				fprintf(fout,"%3d\t%3d\t\t%lf\t%lf\t%lf\n",i,j,u->e[i][j],sqrt(u->r_2[i][j]),sqrt(u->r0_2[i][j]));
			}

	// angles
	if (!noangpot)
	{
		fprintf(fout,"[ angles ]\n");

		for (i=1;i<nat;++i)
			if (u->e_ang[i]<-EPSILON || u->e_ang[i]>EPSILON)
				fprintf(fout,"%d %lf %lf\n",i,u->e_ang[i],u->ang0	[i]);
	}

	if (!nodihpot)
	{
		fprintf(fout,"[ dihedrals ]\n");

		for (i=1;i<nat;++i)
			if (u->e_dih1[i]<-EPSILON || u->e_dih1[i]>EPSILON || u->e_dih3[i]<-EPSILON || u->e_dih3[i]>EPSILON)
				fprintf(fout,"%d %lf %lf %lf %lf\n",i,u->e_dih1[i],u->dih01[i],u->e_dih3[i],u->dih03[i]);
	
		if (u->dih_tabled)
		{
			fprintf(fout,"[ dihedral_weight ]\n");		// atom, weight of table a, of table b, 0=phi 1=psi
			for (i=0;i<nat;++i)
				if (u->dih_pa[i]>EPSILON || u->dih_pb[i]>EPSILON)
					fprintf(fout,"%d\t%lf\t%lf\t%d\n",i,u->dih_pa[i],u->dih_pb[i],u->dih_which[i]);
			fprintf(fout,"[ dihedral_table ]\n");		// bin, phi a, phi b, psi a, psi b
			for (i=0;i<=(int)(360./u->g_dihbin+0.5);++i)
				fprintf(fout,"%d\t%lf\t%lf\t%lf\t%lf\n",i,u->dih_f_phi_a[i],u->dih_f_phi_b[i],u->dih_f_psi_a[i],u->dih_f_psi_b[i]);
		}

		if(u->dih_ram!=0)
		{
			fprintf(fout,"[ Ramachandran_Dihedrals ]\n");
            fprintf(fout,"a/b\tpsi/phi\tstdev\tpsi0/phi0\n");
			//stampo: 1. alfa=0/beta=1
			//	  2. phi=0/psi=1
			//	  3. sigma
			//	  4. dih0
			for(i=0; i<2; ++i) {
				for(j=0;j<2;++j) {
                    if (i == 0) {
                        if (j == 0) fprintf(fout,"a\tf\t%f\t%d\n",u->sigma[i][j],u->dih0[i][j]);
                        else fprintf(fout,"a\tp\t%f\t%d\n",u->sigma[i][j],u->dih0[i][j]);
                    }
                    else{
                        if (j == 0) fprintf(fout,"b\tf\t%f\t%d\n",u->sigma[i][j],u->dih0[i][j]);
                        else fprintf(fout,"b\tp\t%f\t%d\n",u->sigma[i][j],u->dih0[i][j]);
                    }
                }
            }
			fprintf(fout,"[ Alfa/Beta_propensity ]\n");
            fprintf(fout,"ia\tp_a\tp_b\n");
			//stampo:	iaa	prop_a[iaa]	prop_b[iaa]
			for(i=0;i<NAAMAX;++i)
				if(u->ab_propensity[0][i]<LARGE)
					fprintf(fout,"%d\t%lf\t%lf\n",i,u->ab_propensity[0][i],u->ab_propensity[1][i]);
		}
        
	}
	
	if (!nohfields)
	{
		fprintf(fout,"[ hfields ]\n");
		fprintf(fout,"types\th_tot\n");
		for(i=0;i<ntypes;++i)
		{
			fprintf(fout,"%d\t%lf\n",i,u->h_values[i]);
		}
	}


	if (hb)
	{
	fprintf(fout,"[ hydrogen_bonds ]\n");

		for (i=0;i<nat;++i)
		{
			if ((u->hb)[i]==1) ccc='d';
			if ((u->hb)[i]==2) ccc='a';
			if ((u->hb)[i]!=0)  fprintf(fout,"%d \t%c\t%d\n",i,ccc,u->hb_iam[i]);
		}
	}


	if (strcmp(eoutfile,"stdout")) fclose(fout);


}







void	ComputeIAPDB(struct s_polymer *p,struct s_mc_parms *parms){
	int ipol;
	int i;
	for(ipol=0;ipol<parms->npol;++ipol)
	{
	//	fprintf(stderr,"IADB: setting up polymer n. %d\n",ipol);
		for(i=0;i<(p+ipol)->nback;++i)
		{	
			if( !strcmp( (((p+ipol)->back)+i)->type,"N") )
                        (((p+ipol)->back)+i)->iapdb=0;
			if( !strcmp( (((p+ipol)->back)+i)->type,"CA") )
			(((p+ipol)->back)+i)->iapdb=1;
			if( !strcmp( (((p+ipol)->back)+i)->type,"C") )
                        (((p+ipol)->back)+i)->iapdb=2;
		}
		for(i=0;i<(p+ipol)->nback;++i)
                {
          //              fprintf(stderr,"%d\t%d\n",i,(((p+ipol)->back)+i)->iapdb);
                }

	}










}

