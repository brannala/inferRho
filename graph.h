/*
	Copyright, Ying Wang, yingw09@gmail.com
*/

/*Two methods for calculating likelihood given the genealogy.
	1) Assuming only one mutation per site. It is appropriate for low mutation rate.
	2) Any number of mutations per site is possible. The ancestral states at marker locations need to be specified.

	Modified on Nov 12, 2007: implement post-order traversal functions
*/


#include <stdio.h>
#include <assert.h>
#include <iostream>
#include <fstream>
#include <math.h>
#include <vector>
#include <algorithm>
#include <ctype.h>
#include <time.h>
#include <cstring>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_sf_gamma.h>

using namespace std;


#define TIP -1
#define REC 0
#define COAL 1

#define LEFT 1
#define RIGHT 2

#define LEFT_LEFT 3
#define LEFT_RIGHT 4

#define EPSILON 1e-10
#define MAXNRECS 100000
#define SQR2PI 2.5066
#define PERMB 0.000001

#define PI 3.1415926535897932384626433832795

typedef struct{
	double loc;
	int allele;
}locAlle;

typedef int ALLELE;

class Node
{
private:
	int ID;
	Node *leftA;
	Node *rightA;
	Node *leftD;
	Node *rightD;
	double coalTime, recTime;
	double bkpoint;
	int follow;
	ALLELE* leftAncLocs;
	ALLELE* rightAncLocs;
	int leftStart;
	int leftEnd;
	int rightStart;
	int rightEnd;
	int numAlleles;
public:
	Node(int,double, double, int);
	Node(Node&);
	~Node();
	 void setID(int id) {ID=id;}
	void setleftA(Node* lefta){leftA=lefta;}
	void setrightA(Node* righta){rightA=righta;}
	void setleftD(Node* leftd){leftD=leftd;}
	void setrightD(Node* rightd){rightD=rightd;}
	void setcoalTime(double ct) { coalTime=ct;}
	void setrecTime(double rt) { recTime=rt;}
	void setTime(double time){ if(recTime!=0) recTime=time; else coalTime=time;}
	int getID(){return ID;}
	Node* getleftA(){ return leftA;}
	Node* getrightA(){ return rightA;}
	Node* getAnc(){if(leftA!=NULL) return leftA; else return rightA;}
	Node* getDec(){if(leftD!=NULL) return leftD; else return rightD;}
	Node* getleftD(){ return leftD;}
	Node* getrightD(){ return rightD;}
	double getcoalTime(){return coalTime;}
	double getrecTime(){return recTime;}
	double getTime(){ if(recTime!=0) return recTime; else return coalTime;}
	bool isTip();
	bool isCoal(){ if(coalTime!=0) return true; else return false;}
	bool isRec(){ if(recTime!=0) return true; else return false;}

	void setBkpoint(double bk) {bkpoint=bk;}
	double getBkpoint() {return bkpoint;}
	int getFollow(){return follow;}
	void setFollow(int fl) {follow=fl;}

	ALLELE* getLeftAncLocs() {return leftAncLocs;}
	ALLELE* getRightAncLocs() {return rightAncLocs;}
	void setLeftAncLocs(ALLELE*);
	void setRightAncLocs(ALLELE*);
	int getLeftStart() {return leftStart;}
	int getLeftEnd() {return leftEnd;}
	int getRightStart() {return rightStart;}
	int getRightEnd() {return rightEnd;}
	ALLELE* getAncLocs(int dir) {if(dir==LEFT) return leftAncLocs; else return rightAncLocs;}
	 void printAncLocs();
	 void printAncLocs(ofstream&);
	void verifyAncLocs();
	void breakAncLocs(const ALLELE*, int*);
	void unionAncLocs(ALLELE*, ALLELE*, gsl_rng*);
	double updateAncLocs(bool, bool, int*, gsl_rng*);

	int ids[4]; //used for reading graph from files
};


typedef struct{
	Node* node;
	vector<Node*> ancestors;
}nodeAncestors;


typedef struct{
	Node* dec;
	Node* anc;
}decAnc;

typedef struct{
	Node* dec;
	int ancdir;
}decAncdir;


class Graph
{
private:
	int numTips;
	int numLoci;

	Node* Root;
	double TotalTime;
	int numRecs;
	int numInternNodes;
	vector<Node*> NodesVector;

	double logllh;
	double logprior;

public:
	Graph(int, int);
	Graph(Graph&);
	~Graph();
	Graph& operator=(Graph&);
	void copyGraph(Graph&, Graph&);
	void destroy();
	void resetGraph(vector<Node*>&);
	void printGraph(ofstream&);
	void printGraph();
	int getnumRecs(){ return numRecs;}
	Node* getRoot(){return Root;}
	double getTMRCA();

	double getLogllh(){return logllh;}
	void setLogllh(double x) {logllh=x;}
	double getLogprior(){return logprior;}
	void setLogprior(double x) {logprior=x;}

	int getNumInternNodes(){ return numInternNodes;}
	vector<Node*> getNodesVector(){return NodesVector;}

	void traverse(vector<Node*>&, Node*);
	bool containsNode(vector<Node*>&, int);
	void simuBNTree(int**, gsl_rng*);
	void createTipNodes(int**);

	void simuGenealogy(double);
	void addMutations(double, double, vector<double>&, gsl_rng*);
	void forwardTraversal(vector<double>&, double);
	void mutSequency(int*, vector<double>&, double*, double, double);
	int ranchar(gsl_rng*);
	int ranchar2(int, gsl_rng*);
	int ranchar3(int, int, gsl_rng*);
	double getTottimeGraph();

	void simuGenealogyMarkers(double*, double, double*);
	void simuHaplotypes(double*, double, double, double*, double*,int**, double);
	void getTreesFast(vector<Node*>**);
	double totalTreeLengths(vector<Node*>*);
	int simuSNP(double*, gsl_rng*);

	void getConnections(vector<Node*>&, Node*);
	void insertNodeBtTwoNodes(Node*, Node*, Node*);
	bool containsLoop();
	double addRecCoal(int*, gsl_rng*);
	double deleteRecCoal(int*, gsl_rng*);
	void insertNode(Node*, Node*, int);
	double changeBkpointFollow(int*, gsl_rng*);
	double rotate(gsl_rng*);
	void eligibleRecBranches(vector<decAncdir>&, double);
	void eligibleCoalBranches(vector<decAncdir>&, double);
	void eligiblePair(vector<decAncdir>&);

	double moveNode(double, int*, gsl_rng*);
	double changeRec(Node*, double, int*, gsl_rng*);
	double changeCoal(Node*, double, int*, gsl_rng*);
	double changeRoot(double);
	Node* findNode(int);

	void changeOneAncSeq(gsl_rng*, double);

	double calculateLogprior(double*, int*);
	double logpriorARG(double);

	double calculateLogllh(double, int, double*);
	double logllhGraphSingleSite(double, double*, int);
	double logllhGraph(double, double*);

	ALLELE* transHap(Node* dec, Node* cursor);
	int containsLoc(vector<locAlle*>, double);
	int containsLoc(double*, double);
};

typedef struct {
	int* key;
	double frequency;
	int sig;
}MapHap;


class Util
{
public:
	static int compQsortFreq(const void* a , const void*);
	static bool compareTwoNodesT(Node*, Node*);
	static bool compareTwoNodesID(Node*, Node*);
	static bool compareFirstConnection(nodeAncestors*, nodeAncestors*);
	static bool compareTwoLocs(locAlle*, locAlle*);
	static bool compareTwoNumbers(double, double);
	static int randNuc(gsl_rng*);
	static int randNuc2(int, gsl_rng*);
	static int randNuc3(int, int, gsl_rng*);
	static double logGamma(double, double, double);
	static double logNormal(double, double, double);
	static double logBeta(double, double, double);
	static int ResetFinetuneSteps(double*, double*, int);
};

