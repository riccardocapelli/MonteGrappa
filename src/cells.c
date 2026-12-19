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
 * cells.c
 *
 * Cell list of the backbone atoms of the system, used by EnergyMonomerRange
 * to find the residues which can interact with a moved one without scanning
 * the whole system.
 *
 * The space is divided in cubic cells of side L >= rcut + 2*extcap, where
 * rcut is the interaction range of the potential and extcap bounds the radius
 * of the spheres containing the atoms of each residue (CellsSphere); a residue
 * is in the cell of the centre of its sphere, so that two residues in
 * non-neighbouring cells cannot interact. Cells are hashed into a table of buckets (the system
 * has no box); a bucket can contain residues of far cells, which are then
 * discarded by the distance test of the caller. Each bucket is a doubly
 * linked list of residues, indexed globally as offset[chain]+residue.
 *
 * The list follows the coordinates lazily: EnergyMonomerRange updates the
 * residues it is going to evaluate, UpdateChainRanges the residues restored
 * after a rejected move and TotalEnergy rebuilds it after bulk changes. A
 * sphere whose radius exceeds extcap marks the list for a rebuild.
 *
 * Candidates are visited in the same order as the plain loop over all
 * residues, so the energies (and trajectories) are identical with and
 * without cell list; at each rebuild the list is switched off when the
 * system spans too few cells for it to pay off (unless forced).
 *
 * In a periodic box of side L (c->box > 0) there are ncell = floor(L/Lmin)
 * cells per side, indexed directly (no hashing), and distances use the
 * minimum image.
 */

#include "montegrappa.h"

#define CELLS_EXT_MARGIN 0.5		// slack added to the largest sidechain extent (A)

static void CellsKeptAlloc(struct s_cells *c);

/*****************************************************************************
 Sphere containing all the atoms of residue b (global index g): centred in
 their mean position, or in the backbone atom with radius ext if that is
 not larger. Two residues farther than the sum of their radii plus the
 interaction range cannot interact; for a residue with one sidechain atom
 the radius is half its extent.
 *****************************************************************************/
static inline void CellsSphere(struct s_cells *c, int g, struct s_back *b)
{
	double cx=b->pos.x,cy=b->pos.y,cz=b->pos.z,r2,r2max,rad;
	int is;

	for (is=0;is<b->nside;++is) { cx += b->side[is].pos.x; cy += b->side[is].pos.y; cz += b->side[is].pos.z; }
	cx /= b->nside+1; cy /= b->nside+1; cz /= b->nside+1;
	r2max = (b->pos.x-cx)*(b->pos.x-cx) + (b->pos.y-cy)*(b->pos.y-cy) + (b->pos.z-cz)*(b->pos.z-cz);
	for (is=0;is<b->nside;++is)
	{
		r2 = (b->side[is].pos.x-cx)*(b->side[is].pos.x-cx) + (b->side[is].pos.y-cy)*(b->side[is].pos.y-cy) + (b->side[is].pos.z-cz)*(b->side[is].pos.z-cz);
		if (r2 > r2max) r2max = r2;
	}
	rad = sqrt(r2max)*(1.+1e-12) + 1e-12;			// rounding of the square root and of the sums
	if (rad >= b->ext) { cx = b->pos.x; cy = b->pos.y; cz = b->pos.z; rad = b->ext; }
	c->sx[g] = cx; c->sy[g] = cy; c->sz[g] = cz; c->srad[g] = rad;

	// compact copy of the atoms (read by EnergyPairCells)
	is = c->aoff[g];
	c->ax[is] = b->pos.x; c->ay[is] = b->pos.y; c->az[is] = b->pos.z;
	for (++is;is<c->aoff[g+1];++is)
	{
		c->ax[is] = b->side[is-c->aoff[g]-1].pos.x;
		c->ay[is] = b->side[is-c->aoff[g]-1].pos.y;
		c->az[is] = b->side[is-c->aoff[g]-1].pos.z;
	}
}

/*****************************************************************************
 Allocate the cell list of system p (attached to p->cells), whose npol chains
 have the same number of residues as those of topo
 *****************************************************************************/
void CellsAlloc(struct s_polymer *p, struct s_polymer *topo, int npol, int forced, int allowed)
{
	struct s_cells *c;
	struct s_back *b;
	int ic,i,g,k;

	c = (struct s_cells *) calloc(1,sizeof(struct s_cells));
	if (!c) Error("Cannot allocate cell list");

	c->npol = npol;
	c->offset = (int *) calloc(npol+1,sizeof(int));
	if (!c->offset) Error("Cannot allocate cell list");
	for (ic=0;ic<npol;++ic) c->offset[ic+1] = c->offset[ic] + (topo+ic)->nback;
	c->nres = c->offset[npol];

	c->hsize = 1024;
	while (c->hsize < 2*c->nres) c->hsize *= 2;
	c->mask = c->hsize - 1;

	c->head = (int *) malloc(c->hsize*sizeof(int));
	c->next = (int *) malloc(c->nres*sizeof(int));
	c->prev = (int *) malloc(c->nres*sizeof(int));
	c->bucket = (int *) malloc(c->nres*sizeof(int));
	c->chain = (int *) malloc(c->nres*sizeof(int));
	c->res = (int *) malloc(c->nres*sizeof(int));
	c->cand = (int *) malloc(c->nres*sizeof(int));
	c->mark = (unsigned long long *) calloc(c->nres/64+1,sizeof(unsigned long long));
	c->rmask = (unsigned long long *) calloc(c->nres/64+1,sizeof(unsigned long long));
	if (!c->mark || !c->rmask) Error("Cannot allocate cell list");
	c->cbufsize = 64*c->nres + 1024;
	c->cbuf = (int *) malloc(c->cbufsize*sizeof(int));
	if (!c->cbuf) Error("Cannot allocate cell list");
	CellsKeptAlloc(c);
	c->x = (double *) malloc(c->nres*sizeof(double));
	c->y = (double *) malloc(c->nres*sizeof(double));
	c->z = (double *) malloc(c->nres*sizeof(double));
	c->ext = (double *) malloc(c->nres*sizeof(double));
	c->sx = (double *) malloc(c->nres*sizeof(double));
	c->sy = (double *) malloc(c->nres*sizeof(double));
	c->sz = (double *) malloc(c->nres*sizeof(double));
	c->srad = (double *) malloc(c->nres*sizeof(double));
	if (!c->head || !c->next || !c->prev || !c->bucket || !c->chain || !c->res || !c->cand) Error("Cannot allocate cell list");
	if (!c->x || !c->y || !c->z || !c->ext || !c->sx || !c->sy || !c->sz || !c->srad) Error("Cannot allocate cell list");

	for (ic=0;ic<npol;++ic)
		for (i=0;i<(topo+ic)->nback;++i)
		{
			g = c->offset[ic]+i;
			c->chain[g] = ic;
			c->res[g] = i;
		}

	// compact copy of the atoms: the backbone atom of each residue followed by its sidechain
	c->aoff = (int *) malloc((c->nres+1)*sizeof(int));
	c->iaa = (int *) malloc(c->nres*sizeof(int));
	if (!c->aoff || !c->iaa) Error("Cannot allocate cell list");
	c->aoff[0] = 0;
	for (g=0;g<c->nres;++g)
	{
		b = ((topo+c->chain[g])->back)+c->res[g];
		c->aoff[g+1] = c->aoff[g] + 1 + b->nside;
		c->iaa[g] = b->iaa;
	}
	c->ax = (double *) malloc(c->aoff[c->nres]*sizeof(double));
	c->ay = (double *) malloc(c->aoff[c->nres]*sizeof(double));
	c->az = (double *) malloc(c->aoff[c->nres]*sizeof(double));
	c->at = (int *) malloc(c->aoff[c->nres]*sizeof(int));
	if (!c->ax || !c->ay || !c->az || !c->at) Error("Cannot allocate cell list");
	for (g=0;g<c->nres;++g)
	{
		b = ((topo+c->chain[g])->back)+c->res[g];
		c->at[c->aoff[g]] = b->itype;
		for (k=0;k<b->nside;++k) c->at[c->aoff[g]+1+k] = b->side[k].itype;
	}

	c->dirty = 1;
	c->forced = forced;
	c->allowed = allowed || forced;
	c->active = 0;
	p->cells = c;
}

/*****************************************************************************
 Arrays with one entry per bucket (hsize): counts of residues and slots of
 the kept answers of CellsCandidates
 *****************************************************************************/
static void CellsKeptAlloc(struct s_cells *c)
{
	free(c->kstamp); free(c->kx); free(c->ky); free(c->kz); free(c->kmasked); free(c->kstart); free(c->kn); free(c->count); free(c->rcount);
	c->count = (int *) calloc(c->hsize,sizeof(int));
	c->rcount = (int *) calloc(c->hsize,sizeof(int));
	if (!c->count || !c->rcount) Error("Cannot allocate cell list");
	c->kstamp = (unsigned int *) calloc(c->hsize,sizeof(unsigned int));
	c->kx = (int *) malloc(c->hsize*sizeof(int));
	c->ky = (int *) malloc(c->hsize*sizeof(int));
	c->kz = (int *) malloc(c->hsize*sizeof(int));
	c->kmasked = (int *) malloc(c->hsize*sizeof(int));
	c->kstart = (int *) malloc(c->hsize*sizeof(int));
	c->kn = (int *) malloc(c->hsize*sizeof(int));
	if (!c->kstamp || !c->kx || !c->ky || !c->kz || !c->kmasked || !c->kstart || !c->kn) Error("Cannot allocate cell list");
	c->cstamp = 1;
	c->cbufn = 0;
}

// forget the kept answers (a residue changed cell, or rmask changed)
static inline void CellsKeptReset(struct s_cells *c)
{
	c->cbufn = 0;
	if (++c->cstamp == 0)						// wrapped: no slot may look current
	{
		memset(c->kstamp,0,c->hsize*sizeof(unsigned int));
		c->cstamp = 1;
	}
}

/*****************************************************************************
 Flag (set=1) or unflag (set=0) the residues that CellsCandidates leaves out
 when asked (masked): those of chain ip with rig[i]=1 and all those of the
 chains with rigch[c]=1 (either can be NULL). Only when the list is in use,
 and with no residue changing cell between the two calls.
 *****************************************************************************/
void CellsMask(struct s_polymer *p, int ip, const char *rig, const char *rigch, int set)
{
	struct s_cells *c = p->cells;
	int ic,g,d = set ? 1 : -1,linked = (c->active && !c->dirty);

	if (!rig && !rigch) return;
	for (ic=0;ic<c->npol;++ic)
		if ( rigch ? rigch[ic] : ic==ip )
			for (g=c->offset[ic];g<c->offset[ic+1];++g)
				if (rigch || rig[g-c->offset[ic]])
				{
					if (set) c->rmask[g>>6] |= 1ULL << (g&63);
					else c->rmask[g>>6] &= ~(1ULL << (g&63));
					if (linked) c->rcount[c->bucket[g]] += d;
				}
	CellsKeptReset(c);						// the answers kept with another mask
}

/*****************************************************************************
 A move of several chains (flagged in rigch) sets the mask once for all
 the calls of the energy, after updating their cells (CellsUpdateRange):
 returns 1 if it did (the list is in use), and then it must release it
 *****************************************************************************/
int CellsMaskHold(struct s_polymer *p, const char *rigch, double rcut, double box)
{
	struct s_cells *c = p->cells;

	if (!c || !rigch) return 0;
	if (c->dirty) CellsBuild(p,rcut,box);
	if (!c->active) return 0;
	CellsMask(p,0,NULL,rigch,1);
	c->maskheld = 1;
	return 1;
}

void CellsMaskRelease(struct s_polymer *p, const char *rigch)
{
	p->cells->maskheld = 0;
	CellsMask(p,0,NULL,rigch,0);
}

void CellsFree(struct s_polymer *p)
{
	struct s_cells *c = p->cells;

	if (!c) return;
	free(c->offset); free(c->head); free(c->next); free(c->prev);
	free(c->bucket); free(c->chain); free(c->res); free(c->cand); free(c->mark); free(c->rmask);
	free(c->cbuf); free(c->count); free(c->rcount); free(c->kstamp); free(c->kx); free(c->ky); free(c->kz); free(c->kmasked); free(c->kstart); free(c->kn);
	free(c->x); free(c->y); free(c->z); free(c->ext);
	free(c->sx); free(c->sy); free(c->sz); free(c->srad);
	free(c->aoff); free(c->iaa); free(c->ax); free(c->ay); free(c->az); free(c->at);
	free(c);
	p->cells = NULL;
}

static inline int CellCoord(double x, double invL)
{
	return (int) floor(x*invL);
}

static inline int CellBucket(struct s_cells *c, int ix, int iy, int iz)
{
	if (c->box > 0)							// periodic box: wrap the cell indices
	{
		ix %= c->ncell; if (ix < 0) ix += c->ncell;
		iy %= c->ncell; if (iy < 0) iy += c->ncell;
		iz %= c->ncell; if (iz < 0) iz += c->ncell;
		return (ix*c->ncell + iy)*c->ncell + iz;
	}
	return (int) ( ( (unsigned) ix * 73856093u ^ (unsigned) iy * 19349663u ^ (unsigned) iz * 83492791u ) & (unsigned) c->mask );
}

// bucket of the cell of the centre of the sphere of residue g
static inline int SphereBucket(struct s_cells *c, int g)
{
	return CellBucket(c,CellCoord(c->sx[g],c->invL),CellCoord(c->sy[g],c->invL),CellCoord(c->sz[g],c->invL));
}

static inline void CellsUnlink(struct s_cells *c, int g)
{
	c->count[c->bucket[g]] --;
	if (c->prev[g] >= 0) c->next[c->prev[g]] = c->next[g];
	else c->head[c->bucket[g]] = c->next[g];
	if (c->next[g] >= 0) c->prev[c->next[g]] = c->prev[g];
}

static inline void CellsLink(struct s_cells *c, int g, int h)
{
	c->bucket[g] = h;
	c->count[h] ++;
	c->prev[g] = -1;
	c->next[g] = c->head[h];
	if (c->head[h] >= 0) c->prev[c->head[h]] = g;
	c->head[h] = g;
}

/*****************************************************************************
 Rebuild the whole list from the current coordinates
 *****************************************************************************/
void CellsBuild(struct s_polymer *p, double rcut, double box)
{
	struct s_cells *c = p->cells;
	struct s_back *b;
	int g,h,d;
	double extmax=0,lo[3]={1e30,1e30,1e30},hi[3]={-1e30,-1e30,-1e30},v[3],ncells;

	for (g=0;g<c->nres;++g)
	{
		b = ((p+c->chain[g])->back)+c->res[g];
		c->x[g] = b->pos.x; c->y[g] = b->pos.y; c->z[g] = b->pos.z; c->ext[g] = b->ext;
		CellsSphere(c,g,b);
		if (c->srad[g] > extmax) extmax = c->srad[g];
		v[0] = b->pos.x; v[1] = b->pos.y; v[2] = b->pos.z;
		for (d=0;d<3;++d)
		{
			if (v[d] < lo[d]) lo[d] = v[d];
			if (v[d] > hi[d]) hi[d] = v[d];
		}
	}
	c->rcut = rcut;
	c->extcap = extmax + CELLS_EXT_MARGIN;
	c->L = rcut + 2.*c->extcap;
	c->invL = 1./c->L;
	c->box = box;
	if (box > 0)
	{
		if (box < 2.*c->L) Error("The periodic box must be larger than twice the interaction range of two residues (cutoff + 2 x radius of a residue)");
		c->ncell = (int) floor(box/c->L);
		c->L = box/c->ncell;					// cells exactly tile the box
		c->invL = 1./c->L;
		if (c->ncell*c->ncell*c->ncell > c->hsize)
		{
			c->hsize = c->ncell*c->ncell*c->ncell;
			c->head = (int *) realloc(c->head,c->hsize*sizeof(int));
			if (!c->head) Error("Cannot allocate cell list");
			CellsKeptAlloc(c);
		}
	}

	// worth it if the expected candidates (27 cells out of those spanned by the system)
	// plus the cost of visiting the cells are well below scanning all residues
	ncells = 1.;
	for (d=0;d<3;++d) ncells *= (hi[d]-lo[d])*c->invL + 1.;
	if (box > 0) ncells = c->ncell*c->ncell*c->ncell;
	c->active = c->forced || ( c->allowed && c->nres*27./ncells + 60. < 0.5*c->nres );
	c->dirty = 0;
	CellsKeptReset(c);
	if (!c->active) return;

	for (h=0;h<c->hsize;++h) { c->head[h] = -1; c->count[h] = 0; c->rcount[h] = 0; }
	for (g=0;g<c->nres;++g) CellsLink(c,g,SphereBucket(c,g));
	if (c->maskheld)						// (not expected while a mask is held: count it again)
		for (g=0;g<c->nres;++g)
			if ((c->rmask[g>>6] >> (g&63)) & 1ULL) c->rcount[c->bucket[g]] ++;
}

/*****************************************************************************
 Move residue g to the cell of the centre of its sphere (if the list is in
 use), or mark the list for a rebuild if its radius exceeds extcap
 *****************************************************************************/
static inline void CellsRelink(struct s_cells *c, int g)
{
	int h;

	if (!c->active || c->dirty) return;
	if (c->srad[g] > c->extcap) { c->dirty = 1; return; }
	h = SphereBucket(c,g);
	if (h != c->bucket[g])
	{
		CellsUnlink(c,g);
		CellsLink(c,g,h);
		CellsKeptReset(c);
	}
}

/*****************************************************************************
 Sphere of residue i of chain ic after its sidechain changed (AddSidechain)
 *****************************************************************************/
void CellsUpdateSphere(struct s_polymer *p, int ic, int i)
{
	CellsSphere(p->cells,p->cells->offset[ic]+i,((p+ic)->back)+i);
	CellsRelink(p->cells,p->cells->offset[ic]+i);
}

/*****************************************************************************
 Move residues [from,to] of chain ic to the cells of their current position
 *****************************************************************************/
void CellsUpdateRange(struct s_polymer *p, int ic, int from, int to)
{
	struct s_cells *c = p->cells;
	struct s_back *b;
	int i,g;

	if (c->dirty) return;					// will be rebuilt before use
	if (from<0) from=0;
	if (to>(p+ic)->nback-1) to=(p+ic)->nback-1;

	for (i=from;i<=to;++i)
	{
		b = ((p+ic)->back)+i;
		g = c->offset[ic]+i;
		c->x[g] = b->pos.x; c->y[g] = b->pos.y; c->z[g] = b->pos.z; c->ext[g] = b->ext;
		CellsSphere(c,g,b);
		CellsRelink(c,g);
		if (c->dirty) return;
	}
}

/*****************************************************************************
 Residues (global indices, in increasing order) which can interact with
 residue i of chain ic; returns their number and the list in *cand (valid
 until the next call). Returns -1 when they are so many that scanning all
 residues is cheaper. With masked, the residues flagged in c->rmask are
 left out.
 The residues of the 27 cells are collected as bits and read in order: a
 bucket met twice (hash collisions, two cells per side) only sets the same
 bits again. The answer of a cell is kept until a residue changes cell
 (CellsKeptReset): the residues of a moved segment share few cells.
 *****************************************************************************/
int CellsCandidates(struct s_polymer *p, int ic, int i, int masked, const int **cand)
{
	struct s_cells *c = p->cells;
	int ix,iy,iz,dx,dy,dz,n=0,g,w,wmin,wmax,slot,*out,bk[27];
	unsigned int hx[3],hy[3],hz[3];
	unsigned long long bits;

	g = c->offset[ic]+i;
	ix = CellCoord(c->sx[g],c->invL);
	iy = CellCoord(c->sy[g],c->invL);
	iz = CellCoord(c->sz[g],c->invL);

	slot = CellBucket(c,ix,iy,iz);
	if (c->kstamp[slot]==c->cstamp && c->kx[slot]==ix && c->ky[slot]==iy && c->kz[slot]==iz && c->kmasked[slot]==masked)
	{
		*cand = c->cbuf + c->kstart[slot];
		return c->kn[slot];
	}

	// the 27 buckets: the hash (or the wrapped index) is combined from one term per coordinate
	for (dx=0;dx<3;++dx)
		if (c->box > 0)
		{
			w = (ix+dx-1) % c->ncell; if (w < 0) w += c->ncell; hx[dx] = (unsigned) (w*c->ncell*c->ncell);
			w = (iy+dx-1) % c->ncell; if (w < 0) w += c->ncell; hy[dx] = (unsigned) (w*c->ncell);
			w = (iz+dx-1) % c->ncell; if (w < 0) w += c->ncell; hz[dx] = (unsigned) w;
		}
		else
		{
			hx[dx] = (unsigned) (ix+dx-1) * 73856093u;
			hy[dx] = (unsigned) (iy+dx-1) * 19349663u;
			hz[dx] = (unsigned) (iz+dx-1) * 83492791u;
		}
	n = 0;
	for (dx=0;dx<3;++dx)
		for (dy=0;dy<3;++dy)
			for (dz=0;dz<3;++dz)
			{
				bk[n] = (c->box > 0) ? (int) (hx[dx]+hy[dy]+hz[dz]) : (int) ( (hx[dx]^hy[dy]^hz[dz]) & (unsigned) c->mask );
				n ++;
			}

	n = 0;
	wmin = c->nres/64; wmax = 0;
	for (dx=0;dx<27;++dx)
	{
		if (masked && c->count[bk[dx]]==c->rcount[bk[dx]]) continue;	// empty, or only residues to leave out
		for (g=c->head[bk[dx]];g>=0;g=c->next[g])
		{
			w = g>>6;
			c->mark[w] |= 1ULL << (g&63);
			if (w < wmin) wmin = w;
			if (w > wmax) wmax = w;
		}
	}

	for (w=wmin;w<=wmax;++w) n += __builtin_popcountll(c->mark[w]);

	c->kstamp[slot] = c->cstamp; c->kx[slot] = ix; c->ky[slot] = iy; c->kz[slot] = iz; c->kmasked[slot] = masked;
	c->kstart[slot] = c->cbufn;
	*cand = c->cbuf + c->cbufn;
	if (4*n > c->nres)
	{
		for (w=wmin;w<=wmax;++w) c->mark[w] = 0;
		return (c->kn[slot] = -1);
	}
	if (c->cbufn + n > c->cbufsize)
	{
		c->cbufsize = 2*(c->cbufn + n);
		c->cbuf = (int *) realloc(c->cbuf,c->cbufsize*sizeof(int));
		if (!c->cbuf) Error("Cannot allocate cell list");
	}
	out = c->cbuf + c->cbufn;
	*cand = out;

	n = 0;
	for (w=wmin;w<=wmax;++w)
	{
		bits = c->mark[w];
		if (masked) bits &= ~c->rmask[w];
		for (; bits; bits &= bits-1) out[n++] = (w<<6) + __builtin_ctzll(bits);
		c->mark[w] = 0;
	}
	c->cbufn += n;
	return (c->kn[slot] = n);
}

/*****************************************************************************
 Debug aid (echeck): number of residues whose compact copy or cell does not
 match their current coordinates
 *****************************************************************************/
int CellsCheck(struct s_polymer *p)
{
	struct s_cells *c = p->cells;
	struct s_back *b;
	int g,k,nbad=0;
	double sx,sy,sz,srad;

	if (!c || c->dirty) return 0;
	for (g=0;g<c->nres;++g)
	{
		b = ((p+c->chain[g])->back)+c->res[g];
		if (c->x[g]!=b->pos.x || c->y[g]!=b->pos.y || c->z[g]!=b->pos.z || c->ext[g]!=b->ext) { nbad++; continue; }
		if (c->ax[c->aoff[g]]!=b->pos.x || c->ay[c->aoff[g]]!=b->pos.y || c->az[c->aoff[g]]!=b->pos.z) { nbad++; continue; }
		for (k=0;k<b->nside;++k)
			if (c->ax[c->aoff[g]+1+k]!=b->side[k].pos.x || c->ay[c->aoff[g]+1+k]!=b->side[k].pos.y || c->az[c->aoff[g]+1+k]!=b->side[k].pos.z) break;
		if (k < b->nside) { nbad++; continue; }
		sx = c->sx[g]; sy = c->sy[g]; sz = c->sz[g]; srad = c->srad[g];
		CellsSphere(c,g,b);
		if (sx!=c->sx[g] || sy!=c->sy[g] || sz!=c->sz[g] || srad!=c->srad[g]) { nbad++; continue; }
		if (c->active)
		{
			if (SphereBucket(c,g) != c->bucket[g]) nbad++;
		}
	}
	return nbad;
}

