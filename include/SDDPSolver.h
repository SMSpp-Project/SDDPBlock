/*--------------------------------------------------------------------------*/
/*------------------------- File SDDPSolver.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the SDDPSolver class, implementing the Solver interface,
 * for multistage linear stochastic programming problems defined by the
 * SDDPBlock. This is a wrapper for the SDDP method implemented by the
 * STochastic OPTimization library (StOpt):
 *
 * https://gitlab.com/stochastic-control/StOpt
 *
 * \author Rafael Durbano Lobato \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Rafael Durbano Lobato, Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __SDDPSolver
 #define __SDDPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>
#include <atomic>
#include <Eigen/Dense>
#include "BlockSolverConfig.h"
#include "ScenarioSimulator.h"
#include "SDDPBlock.h"
#include "Solver.h"
#include "StOpt/sddp/OptimizerSDDPBase.h"
#include "StOpt/sddp/SDDPFinalCut.h"

#ifdef USE_MPI
#include <boost/mpi/communicator.hpp>
#endif

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

class BendersBFunction;
class StochasticBlock;

/*--------------------------------------------------------------------------*/
/*------------------------------- CLASSES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup SDDPSolver_CLASSES Classes in SDDPSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS SDDPSolver -------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// an SDDP solver for multistage linear stochastic programming problems
/**
 * SDDPSolver derives from Solver and implements the Stochastic Dual Dynamic
 * Programming (SDDP) method for multistage linear stochastic problems; in
 * fact, it works as a wrapper for the SDDP solver implemented by the
 * STochastic OPTimization (StOpt) library, which is publicly available at
 * https://gitlab.com/stochastic-control/StOpt. This SDDPSolver can be
 * attached to an SDDPBlock whose subproblems are linear, i.e., one that has
 * the following form:
 *
 * \f[
 *    \min_{\substack{x_0 \in \mathbb{R}^{n_0} \\ W_0 x_0 + U_0 x_{-1} = h_0\\
 *                    x_0 \ge 0}} c_0^{\top}x_0 +
 *    \mathbb{E} \left \lbrack
 *    \min_{\substack{x_1 \in \mathbb{R}^{n_1} \\ W_1 x_1 + U_1 x_0 = h_1\\
 *                    x_1 \ge 0}} c_1^{\top}x_1 +
 *    \mathbb{E} \left \lbrack \dots +
 *    \mathbb{E} \left \lbrack
 *    \min_{\substack{x_{T-1} \in \mathbb{R}^{n_{T-1}} \\
 *          W_{T-1} x_{T-1} + U_{T-1} x_{T-2} = h_{T-1}\\
 *                    x_{T-1} \ge 0}} c_{T-1}^{\top}x_{T-1}
 *    \right\rbrack \right\rbrack\right\rbrack,
 * \f]
 *
 * where \f$ T \f$ is called the time horizon and \f$ \xi = \{ (h_t, c_t, W_t,
 * U_t) \}_{t \in \{1, \dots, T-1\}} \f$ is a stochastic process, which means
 * that some (or all) of the components of the matrices \f$ W_t \f$ and
 * \f$ U_t \f$ and the vectors \f$ h_t \f$ and \f$ c_t \f$ may be random
 * variables. Notice that \f$ x_{-1} \f$ and \f$ (h_0, c_0, W_0, U_0) \f$,
 * which we denote by \f$ \xi_0 \f$, are deterministic; hence, the term
 * \f$ U_0 x_{-1} \f$ in the first stage problem could be disregarded (i.e.,
 * we could have \f$ U_0 = 0 \f$ or \f$ x_{-1} = 0 \f$ without loss of
 * generality), but we keep it in order to have all subproblems with the same
 * structure, which simplifies our approach. The data \f$ \xi_0 \f$ of the
 * first stage are those of the scenario given by #intFirstStageScenarioId
 * (the 0-th by default), in every backward and forward pass, or those already
 * in the sub-Block if it is negative: an SDDPBlock whose scenarios differ in
 * the first stage is trained on the first stage of that scenario alone, not
 * on the expectation over the scenarios [see SDDPBlock].
 *
 * We shall distinguish two types of random variables: the convex and
 * the non-convex random variables.
 *
 * - We call *convex random variables* those that can only appear in the
 *   right-hand side of the constraints, i.e., they can only be part of the
 *   vectors \f$ h_t \f$ for \f$ t \in \{1, \dots, T-1\} \f$.
 *
 * - We call *non-convex random variables* those that can only appear in the
 *   left-hand side of the constraints or in the objective function, i.e.,
 *   they can only be part of the matrices \f$ W_t \f$ or the vectors
 *   \f$ c_t \f$ for \f$ t \in \{1, \dots, T-1\} \f$.
 *
 * Among the convex random variables we further distinguish the *time-related
 * random variables*, which depend on some random data of the previous stage,
 * from the *time-independent random variables*, which do not depend on random
 * variables of previous stages; note that we do not allow non-convex random
 * variables to be time-related. We also denote the \f$t\f$-th random variable
 * of the stochastic process \f$ \xi \f$ as
 *
 * \f[  \xi_t = ( \omega_t , \nu_t ) \f]
 *
 * where \f$ \omega_t \f$ is a convex random vector and \f$ \nu_t \f$
 * is a non-convex random vector, for \f$ t \in \{1, \dots, T-1\}
 * \f$. The random vector \f$ \omega_t \f$, for \f$ t \in \{1, \dots,
 * T-1\} \f$, is divided into time-related and time-independent random
 * vectors as follows:
 *
 * \f[
 *    \omega_t = ( \omega_t^{\text{dep}} , \omega_t^{\text{ind}} ).
 * \f]
 *
 * This means that the first components of the random vector \f$
 * \omega_t \f$ are time-related random variables and the last
 * components are time-independent random variables. We also define
 * \f$ \omega_{-1}^{\text{dep}} \f$ in order for the first stage
 * problem to (artificially) present the same dependence as the other
 * subproblems do. For each \f$ t \in \{0, \dots, T-1\}\f$, we call
 *
 * \f[
 *    \min_{\substack{x_t \in \mathbb{R}^{n_t}\\
 *                    W_t x_t + U_t x_{t-1} = h_t\\
 *                    x_t \ge 0}} c_t^{\top}x_t +
 *    \mathcal{V}_{t+1}(x_t, \omega_t^{\text{dep}})
 * \f]
 *
 * the problem associated with stage \f$ t \f$, where
 *
 * \f[
 *    \mathcal{V}_{t+1}(x_t, \omega_t^{\text{dep}}) =
 *      \mathbb{E}
 *        \left\lbrack
 *          V_{t+1}(x_t, \xi_{t+1}) \mid \omega_t^{\text{dep}}
 *        \right\rbrack
 * \f]
 *
 * is the (expected value) cost-to-go function (also called value
 * function, future value function, future cost function), with
 * \f$ \mathcal{V}_{T} \f$ the terminal value function, which is
 * identically zero unless last-stage cuts or a finite global bound are
 * given (in the PolyhedralFunction of the last stage or, the cuts, by
 * #vdblLastStageCuts, see SDDPBlock), and
 *
 * \f[
 *    V_{t}(x_{t-1}, \xi_{t}) =
 *    \min_{\substack{x_t \in \mathbb{R}^{n_t} \\
 *                    W_t x_t + U_t x_{t-1} = h_t\\
 *                    x_t \ge 0}} c_t^{\top}x_t +
 *    \mathcal{V}_{t+1}(x_t, \omega_t^{\text{dep}})
 * \f]
 *
 * with given \f$ x_{-1} \f$ and (deterministic)
 * \f$ \xi_0\f$. We consider an approximation to the problem
 * associated with stage \f$ t \in \{0, \dots, T-1\} \f$ as the problem
 *
 * \f[
 *    \min_{\substack{x_t \in \mathbb{R}^{n_t} \\
 *                    W_t x_t + U_t x_{t-1} = h_t\\
 *                    x_t \ge 0}} c_t^{\top}x_t +
 *    \mathcal{P}_{t+1}(x_t)
 * \f]
 *
 * where \f$ \mathcal{P}_{t+1}(x_t) \f$ is a polyhedral
 * function, i.e., it is a function of the form
 *
 * \f[
 *    \mathcal{P}_{t+1}(x_t) = \max_{j \in \mathcal{J}_t}
 *                       \{ \alpha_{t,j} + \beta_{t,j}^{\top} x_t \}
 * \f]
 *
 * with \f$ \beta_{t,j} \in \mathbb{R}^{n_t} \f$ and \f$ \alpha_{t,j} \in
 * \mathbb{R} \f$ for each cut \f$ j \in \mathcal{J}_t \f$ (in fact,
 * \f$ \mathcal{P}_{t+1} \f$ depends only on the state part of \f$ x_t \f$,
 * and it may have a global lower bound; see SDDPBlock, which also describes
 * how the state is passed between stages, how the cuts are obtained from the
 * dual values of the rows into which the state is written, and how the
 * initial conditions that are not in the state are treated).
 *
 * \par The method and its sources
 *
 * The method is the Stochastic Dual Dynamic Programming of [Pereira and
 * Pinto, Math. Programming 52 (1991), 359-375], a sampled form of the
 * nested Benders decomposition of [Birge, Oper. Res. 33(5) (1985),
 * 989-1007]: each iteration does a backward pass, which adds to every
 * \f$ \mathcal{P}_{t+1} \f$ a cut averaged over the scenarios of
 * #intNbSimulBackward and gives the backward value \f$ \underline{z} \f$
 * (the value of the problem of the first stage, a lower bound when all the
 * scenarios are used), and a forward pass, which simulates the policy given
 * by the current cuts on #intNbSimulForward scenarios and gives the states
 * at which the next backward pass computes the cuts. Every #intNStepConv
 * iterations a further forward pass on #intNbSimulCheckForConv scenarios
 * gives the forward value \f$ \bar{z} \f$, the average cost of the policy
 * on them, an estimate of an upper bound in the sense of [Shapiro, EJOR
 * 209(1) (2011), 63-72]; the stopping rule is given at #intNStepConv. The
 * convergence of the method in finitely many iterations, for finitely many
 * scenarios per stage, is proved in [Philpott and Guan, Oper. Res. Lett.
 * 36(4) (2008), 450-455].
 *
 * The passes are those of StOpt [Gevret et al., "STochastic OPTimization
 * library in C++", HAL hal-01361291], whose function backwardForwardSDDP()
 * compute() calls; the problems of the stages are solved by the Solvers
 * attached to the inner Blocks of the BendersBFunctions
 * (#intForwardSolverIndex and #intBackwardSolverIndex). If
 * #vintMeshDiscretization is not empty, the cuts are conditional to the
 * random data: StOpt partitions the simulated particles of each stage into
 * the cells of a mesh and computes the cuts by a local linear regression on
 * each cell (StOpt's LocalLinearRegressionForSDDP), so that the cost-to-go
 * function depends on the random data of the stage as well as on the state;
 * this is meant for random data with memory between the stages, while for
 * stage-wise independent data the mesh is left empty and the cuts are the
 * averages over the scenarios.
 *
 * \par Cuts after a change of the scenarios
 *
 * compute() leaves in the PolyhedralFunctions the cuts it has found, and the
 * next compute() starts from them; this is a warm start as long as the data
 * do not change. When the scenarios of the SDDPBlock change [see
 * SDDPBlock::set_scenarios()], the cuts are those of the old random data,
 * and they need not underestimate (for a minimization) the cost-to-go
 * functions of the new ones: if the change lowers the costs, the lower bound
 * given by the old cuts may be above the new optimal value. The next
 * compute() reads the new scenarios and, as #intCutsOnChange says, either
 * removes the cuts (the default: a solution from scratch, whose bounds are
 * valid), or keeps them as they are, or moves them by an amount that makes
 * them valid for the new data, which is what follows. We write it for a
 * minimization; for a maximization the cuts are upper bounds, every
 * inequality on the values of the stages is reversed, and the cuts are moved
 * up.
 *
 * Let \f$ V_t( z , \xi ; F ) \f$ be the optimal value of the problem of stage
 * \f$ t \f$ with incoming state \f$ z \f$, random data (sub-scenario)
 * \f$ \xi \f$ and cost-to-go function \f$ F \f$ of its outgoing state, so
 * that \f$ \mathcal{V}_t( z ) = \sum_s q_s V_t( z , \xi_{t,s} ;
 * \mathcal{V}_{t+1} ) \f$ with weights \f$ q_s \geq 0 \f$ summing to 1 on
 * the \f$ N \f$ sub-scenarios \f$ \xi_{t,s} \f$ of stage \f$ t \f$ (equal
 * weights for the unconditional expectation, the weights of the regression
 * or of the sampled scenarios otherwise, cf. SDDPBlock). The assumption is
 * that each entry \f$ i \f$ of a sub-scenario, in the random data group
 * \f$ g( i ) \f$, has two constants \f$ L^-_{g(i)} , L^+_{g(i)} \geq 0 \f$
 * (#vdblScenarioLipschitz) such that
 *
 * \f[
 *   V_t( z , \xi' ; F ) \;\geq\; V_t( z , \xi ; F ) - \delta( \xi , \xi' )
 *   \;, \qquad
 *   \delta( \xi , \xi' ) = \sum_i \Big( L^-_{g(i)} [ \xi_i - \xi'_i ]_+ +
 *                          L^+_{g(i)} [ \xi'_i - \xi_i ]_+ \Big)
 *   \tag{A}
 * \f]
 *
 * for each stage \f$ t \f$, state \f$ z \f$ and pair of sub-scenarios
 * \f$ \xi , \xi' \f$, with \f$ F = \mathcal{V}_{t+1} \f$ the cost-to-go
 * function of the old data (a fortiori, if (A) holds for every \f$ F \f$,
 * as in most of the examples below), i.e., that a decrease (increase) by
 * one unit of the \f$ i \f$-th random datum cannot decrease the value of a
 * stage by more than \f$ L^-_{g(i)} \f$ (\f$ L^+_{g(i)} \f$).
 * Let then \f$ \xi_{t,s} \f$ and \f$ \xi'_{t,s} \f$ be the old and the new
 * sub-scenario of stage \f$ t \f$ in scenario \f$ s \f$, the number of
 * scenarios being the same, \f$ \delta_{t,s} = \delta( \xi_{t,s} ,
 * \xi'_{t,s} ) \f$,
 *
 * \f[
 *   \Delta_t = \frac{1}{N} \sum_{s=1}^N \delta_{t,s}
 *   \quad \text{or} \quad
 *   \Delta_t = \max_s \delta_{t,s} \;, \qquad
 *   D_t = \sum_{\tau = t + 1}^{T - 1} \Delta_\tau
 *   \quad ( t = 0 , \dots , T - 2 ) \;,
 * \f]
 *
 * the mean being used when the backward pass averages the cuts of all the
 * scenarios with equal weights (no #vintMeshDiscretization,
 * #intNbSimulBackward equal to the number of scenarios, and no sampling with
 * replacement) and the maximum otherwise. Then, with \f$ \mathcal{V}' \f$
 * the cost-to-go functions of the new data and the terminal one unchanged,
 *
 * \f[
 *   \mathcal{V}'_{t+1}( z ) \;\geq\; \mathcal{V}_{t+1}( z ) - D_t
 *   \quad \text{for all } z \text{ and } t = 0 , \dots , T - 2 \;. \tag{B}
 * \f]
 *
 * Indeed, (B) holds for \f$ t = T - 1 \f$ with \f$ D_{T-1} = 0 \f$, since
 * \f$ \mathcal{V}_T \f$ is data of the problem. If it holds for \f$ t + 1
 * \f$, then for each scenario \f$ s \f$
 *
 * \f[
 *   V_{t+1}( z , \xi'_{t+1,s} ; \mathcal{V}'_{t+2} ) \geq
 *   V_{t+1}( z , \xi'_{t+1,s} ; \mathcal{V}_{t+2} ) - D_{t+1} \geq
 *   V_{t+1}( z , \xi_{t+1,s} ; \mathcal{V}_{t+2} ) - \delta_{t+1,s} -
 *   D_{t+1}
 * \f]
 *
 * where the first inequality holds because lowering the objective function
 * of a problem by at most a constant lowers its optimal value by at most the
 * same constant, and the second is (A); averaging over the scenarios with
 * the weights \f$ q_s \f$ gives (B) for \f$ t \f$, with \f$ \Delta_{t+1} \f$
 * the mean when the weights are equal and the maximum for any weights. As a
 * consequence, a cut \f$ \alpha + \beta^\top z \f$ that underestimates
 * \f$ \mathcal{V}_{t+1} \f$ (the PolyhedralFunction of stage \f$ t \f$)
 * gives the cut \f$ \alpha - D_t + \beta^\top z \f$ that underestimates
 * \f$ \mathcal{V}'_{t+1} \f$, and so does the global bound of that
 * PolyhedralFunction lowered by \f$ D_t \f$; a random cut of stage \f$ t \f$
 * and scenario \f$ s \f$, which underestimates \f$ V_t( \cdot , \xi_{t,s} ;
 * \mathcal{V}_{t+1} ) \f$, is lowered by \f$ \delta_{t,s} + D_t \f$ (with
 * \f$ D_{T-1} = 0 \f$). The cuts are moved in this way at the beginning of
 * compute() [see SDDPBlock::shift_cuts()], and the backward value of its
 * first iteration, being the value of the first stage with the moved cuts,
 * is a lower bound for the new data. Of course, the cuts underestimate
 * the new cost-to-go functions only to the extent that they underestimated
 * the old ones: (B) moves the inequality, whatever the reason for which it
 * held (cf. SDDPBlock for the convexity that it requires). Neither does the
 * amount depend on the state, nor on the cut, hence it costs nothing beyond
 * reading the scenarios, and it lowers the whole approximation of each stage
 * rigidly; when a change of an entry has no constant (a negative entry of
 * #vdblScenarioLipschitz), \f$ D_t \f$ is infinite at the stages before it
 * and their cuts are removed instead, as they are, at all the stages, when
 * the number of scenarios changes.
 *
 * The constants are properties of the model of the stages, which the
 * SDDPSolver cannot compute, and a valid one is often at hand. If a random
 * datum is the right-hand side of a row (say, the demand of a bus at an
 * instant in an energy balance) that has a deficit variable, of cost
 * \f$ c \f$ per unit, with enough capacity and in no other row, then
 * \f$ L^- = c \f$: an optimal solution for the smaller datum, plus the
 * difference in the deficit, is feasible for the larger one, whatever
 * \f$ z \f$ and \f$ F \f$ are; symmetrically, \f$ L^+ = 0 \f$ if any
 * solution for a datum can be turned into one for a smaller datum at no
 * larger cost (say, by producing less, from units with no minimum output,
 * or by spilling the water that would have been turbined). If the datum is
 * the cost \f$ c_j \f$ of a variable with bounds \f$ l_j \leq x_j \leq u_j
 * \f$, then \f$ V_t \f$ changes by at least \f$ \min \{ ( c'_j - c_j ) l_j ,
 * ( c'_j - c_j ) u_j \} \f$, hence \f$ L^- = \max \{ u_j , 0 \} \f$ and
 * \f$ L^+ = \max \{ - l_j , 0 \} \f$, summed over the variables (say, the
 * instants) whose cost the datum is. If the datum is an upper bound on a
 * variable (say, the available power of an intermittent unit) or an inflow
 * of a reservoir that can spill, a decrease shrinks the feasible region,
 * hence \f$ L^- = 0 \f$; an increase of such an inflow by one unit cannot
 * decrease the value by more than the value of a unit of water in
 * \f$ F \f$ and in the stage, i.e., by more than the energy it gives times
 * the cost of the deficit it can replace at most.
 *
 * The price of a constant valid for every z and F is that the amount may be
 * much larger than the actual change of the cost-to-go functions: with
 * \f$ L^- \f$ the cost of the deficit, which is usually far above the
 * marginal prices of the stages at the optimum, moving the cuts saves part
 * of the solution only for small changes of the data, and for larger ones
 * the cuts are moved so far down that the next compute() does about what a
 * solution from scratch does (which is why the default is 2). A tighter
 * amount would come from updating each cut by the derivative of the value
 * of its stage w.r.t. the data, read from the dual solution that gave the
 * cut, as the cut sharing of [Infanger and Morton, Math. Programming 75
 * (1996), 241-256] does for right-hand sides that depend on those of the
 * previous stage; this needs that derivative, which the SDDPBlock does not
 * provide.
 *
 * The changes of the data of the stages that are not
 * in the scenarios are not covered: they come to the SDDPSolver as
 * NBModification of the SDDPBlock, which say nothing of what has changed,
 * and the cuts are left as they are; a datum that is to change between two
 * calls to compute() can be put in the scenarios, with the same value in
 * all of them.
 */

class SDDPSolver : public Solver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Types
 *  @{ */

/*--------------------------------------------------------------------------*/
 /// public enum for the possible return values of compute()
 /** Public enum "extending" Solver::sol_type with more detailed values
  * specific to SDDPSolver. */

 enum sol_type_SDDP_S {
  kCurveCross = sol_type::kLastSolverError
  ///< backward and forward curves are crossing
  /**< The convergence of the method is checked every #intNStepConv iterations
   * by computing a "special" forward value. See #intNStepConv for
   * details. The method stops as soon as the sign of the difference between
   * the backward value and this forward value changes from an iteration to
   * the next, and then, if the accuracy has not been reached, compute()
   * returns this status. With exact bounds the sign cannot change: the
   * backward value is a lower bound when #intNbSimulBackward is the number
   * of scenarios, and the forward value is the expected cost of the policy
   * when #intNbSimulCheckForConv is. With fewer simulations they are
   * estimates on samples of the scenarios, and the curves cross when a
   * forward sample happens to be cheaper than the backward one and the next
   * one dearer, or conversely; more simulations in the two passes are the
   * remedy. */
 };  // end( sol_type_SDDP_S )

/*--------------------------------------------------------------------------*/
 /// public enum for the int algorithmic parameters
 /** Public enum describing the different types of algorithmic
  * parameters of "int" type that the SDDP solver has, besides those
  * defined in Solver. The value intLastAlgPar is provided so that the
  * list can be easily further extended by derived classes. */

 enum int_par_type_SDDP_S {

  intNStepConv = int_par_type_S::intLastAlgPar ,
  ///< Frequency at which the convergence is checked
  /**< An iteration performs one backward pass and one forward pass [see
   * the general notes]; at the first iteration and then every
   * intNStepConv iterations, an extra forward pass on
   * #intNbSimulCheckForConv scenarios gives the forward value
   * \f$ \bar{z}_k \f$, while the backward value
   * \f$ \underline{z}_k \f$ is given by every backward pass. The
   * iterations, done by StOpt, stop at the first such iteration
   * \f$ k \f$ where
   *
   *   \f[
   *     \left | \frac{ \underline{z}_k - \bar{z}_k }
   *                  { \bar{z}_k } \right | \le \epsilon
   *   \f]
   *
   * (with \f$ | \underline{z}_k | \f$ on the left if
   * \f$ \bar{z}_k = 0 \f$), where \f$ \epsilon \f$ is #dblAccuracy,
   * or where the sign of \f$ \underline{z}_k - \bar{z}_k \f$ differs
   * from that of the previous check (the curves cross), or after #intMaxIter
   * iterations. compute() then decides its status on the last values
   * \f$ \underline{z} \f$ and \f$ \bar{z} \f$ with its own measure
   *
   *   \f[
   *     \delta = \frac{ | \underline{z} - \bar{z} | }
   *                    { \max\{ 1 , \underline{z} \} } \;,
   *   \f]
   *
   * which is relative for \f$ \underline{z} \ge 1 \f$ and absolute
   * otherwise: it returns kCurveCross if the curves have crossed and
   * \f$ \delta > \epsilon \f$; kOK if \f$ \delta \le \epsilon \f$ or
   * the test of StOpt above has been met; kStopIter if #intMaxIter
   * iterations have been done; kError otherwise. The two measures differ
   * in the denominator, hence the iterations may stop with
   * \f$ \delta > \epsilon \f$ and status kOK when
   * \f$ | \bar{z} | > \max\{ 1 , \underline{z} \} \f$. Both bounds are
   * estimates unless #intNbSimulBackward and #intNbSimulCheckForConv are
   * the number of scenarios [see kCurveCross and Shapiro (2011) in the
   * general notes]. The default value for intNStepConv is 1. */

  intPrintTime ,
  ///< Indicates whether computational time should be displayed
  /**< If nonzero, StOpt prints the time of every backward and forward pass
   * on std::cout and on its output stream, which is the log of the
   * SDDPSolver if #intLogVerb is at least 2 and nothing otherwise; if zero,
   * it does not. Only the first MPI rank prints. The default value for
   * intPrintTime is 1. */

  intNbSimulCheckForConv ,
  ///< Number of simulations considered when checking convergence
  /**< This parameter determines the number of simulations that must
   * be considered during the forward pass that computes the upper
   * bound used for checking convergence. See the comments for the
   * parameter #intNStepConv for more details. The simulations are
   * distinct scenarios, drawn at random without replacement, hence this
   * value can be at most the number of scenarios, or compute() throws
   * std::invalid_argument; the forward value is the expected cost of the
   * policy only when it is equal to the number of scenarios, and otherwise
   * an estimate of it, which may be below the backward value [see
   * kCurveCross]. The default value for intNbSimulCheckForConv is 1. */

  intNbSimulBackward ,
  ///< Number of simulations considered in the backward pass
  /**< This parameter determines the number of simulations that must be
   * considered during the backward pass, i.e., the scenarios over which
   * the expectation that gives a cut is taken. They are drawn without
   * replacement, hence there can be at most as many as the scenarios, or
   * compute() throws std::invalid_argument, and with the same seed at
   * every backward pass, hence they are the same scenarios at every
   * iteration: with fewer than all the scenarios the cuts and the backward
   * value are those of the problem restricted to that sample, and the
   * backward value is no lower bound on the problem with all of them. By
   * default, this number is equal to the number of scenarios. */

  intNbSimulForward ,
  ///< Number of simulations considered in the forward pass
  /**< This parameter determines the number of simulations that must be
   * considered during the forward pass. They are distinct scenarios,
   * drawn at random without replacement, hence there can be at most as
   * many as the scenarios, or compute() throws std::invalid_argument. By
   * default, this number is 1. */

  intOutputFrequency ,
  ///< The frequency at which file outputs are performed
  /**< This parameter determines the frequency at which file outputs are
   * performed (saving the approximations to the future cost functions or
   * serializing an SDDPSolverState). If it is positive, these file outputs
   * are performed every #intOutputFrequency iterations and once at the end of
   * compute() to the files specified by the #strOutputFile, #strStateFile,
   * and #strRandomCutsFile parameters. The default value for this parameter
   * is 0 (i.e., no file output is performed). */

  intFirstStageScenarioId ,
  ///< The id of the scenario to be considered at the first stage
  /**< This parameter specifies the id of the scenario that must be considered
   * while solving the subproblem at the first stage, in all the backward and
   * forward passes, since the first stage is deterministic [see the general
   * notes]. If it is negative, it
   * means that no scenario must be set while solving the sub-problem at the
   * first stage (i.e., the data for that subproblem has already been set,
   * except possibly the initial state). If it is nonnegative, it must be a
   * number between 0 and the total number of scenarios minus 1. By default,
   * its value is 0. */

  intForwardSimulatorSeed ,
  ///< The seed for the forward simulator
  /**< This is the seed of the random generator of the forward simulator,
   * which draws the scenarios of the forward passes [see
   * #intNbSimulForward]: the same seed gives the same sequence of
   * scenarios. By default, its value is 93645. */

  intRepresentativePoolSize ,
  ///< Pool size for the representative scenario subset
  /**< If positive, set_Block() calls init_representative_pool(value)
   * on the attached ScenarioGenerator: for a single-stage generator
   * this restricts the universe to \p value representatives; for a
   * :MultiStageScenarioGenerator (necessarily stage-independent) the
   * same \p value is applied to *every* stage by looping
   * init_representative_pool() + View::descend() through all stages.
   *
   * If non-positive (the default, -1), set_Block() does *not* call
   * init_representative_pool(): the generator is left in its
   * post-deserialize canonical state (full universe per stage), which
   * is what most SDDPSolver runs want.
   *
   * To set per-stage sizes for a multi-stage generator (different
   * \p s_t per stage), use #vintRepresentativePoolSize instead; if
   * both are non-default, #vintRepresentativePoolSize takes
   * precedence. The default value for this parameter is -1. */

  intForwardSolverIndex ,
  ///< The index of the Solver to be used in the forward step
  /**< This parameter determines the index, in the list of the Solvers
   * registered to the inner Block of each BendersBFunction, of the Solver
   * that solves the problems of the stages in the forward passes [see
   * #intBackwardSolverIndex]. Its default value is 0. */

  intBackwardSolverIndex ,
  ///< The index of the Solver to be used in the backward step
  /**< This parameter determines the index, in the list of the Solvers
   * registered to the inner Block of each BendersBFunction, of the Solver
   * that solves the problems of the stages in the backward passes, whose
   * dual values give the cuts. The two indices allow, e.g., a continuous
   * relaxation in the backward pass (so that the cuts are valid for a
   * convex underestimate of the cost-to-go function, see the notes of
   * SDDPBlock) and the integer problem in the forward pass (so that the
   * simulated policy is feasible); the cuts are then those of the
   * relaxation, which is not the Lagrangian cuts of SDDiP [Zou, Ahmed and
   * Sun, Math. Programming 175 (2019), 461-502], and the method need not
   * converge to the optimum of the integer problem. Its default value is
   * 0. */

  intCutsOnChange ,
  ///< What is done of the cuts when the scenarios change
  /**< This parameter decides what the next compute() does of the cuts of the
   * PolyhedralFunctions, and of the random cuts, after the scenarios of the
   * SDDPBlock have changed [see SDDPBlock::set_scenarios()]:
   *
   * - 0: they are kept as they are, i.e., as valid for the new random data,
   *   which they need not be;
   *
   * - 1: they are moved by the amount that keeps them valid under the
   *   assumption given by #vdblScenarioLipschitz, and removed at the stages
   *   where that amount is not finite;
   *
   * - 2: they are removed, as in a solution from scratch.
   *
   * See "Cuts after a change of the scenarios" in the notes of the class.
   * The default value is 2. */

  intAcceptStop ,
  ///< Whether a backward pass takes the cut of a Solver stopped at a limit
  /**< If 0 (the default), a problem of a stage whose Solver returns anything
   * but kOK or kLowPrecision ends compute() with an exception, as all the
   * others. If 1, in the backward passes only, a Solver that has stopped
   * at its limit on the iterations or on the time (kStopIter or kStopTime)
   * gives the cut all the same, provided that the BendersBFunction has a
   * diagonal linearization and that the bound of the Solver its constant
   * is made of (the lower one for a minimization) is finite. Such a cut is
   * valid, if weaker than that of an optimal solution, when the bound and
   * the dual solution of the Solver describe the same dual point, which a
   * CDASolver ensures after kStopIter and kStopTime [see
   * CDASolver::get_dual_solution()]: e.g., the dual function of a
   * LagrangianDualSolver at any multipliers, with the subgradient of the
   * components solved at the same ones, is below the value of the stage.
   * The forward passes, which need the value and the solution of the
   * stage, still accept kOK and kLowPrecision only. Each cut so taken
   * writes a warning on the log, and get_number_accepted_stops() counts
   * them. Since SMS++ 0.9.0. */

  intLastAlgPar
  ///< First allowed new double parameter for derived classes
  /**< Convenience value for easily allow derived classes
   * to extend the set of int algorithmic parameters. */

 };  // end( int_par_type_SDDP_S )

/*--------------------------------------------------------------------------*/
 /// public enum for the double algorithmic parameters
 /** Public enum describing the different types of algorithmic
  * parameters of "double" type that the SDDPSolver has, besides those
  * defined in Solver. The value dblLastAlgPar is provided so that the
  * list can be easily further extended by derived classes. */

 enum dbl_par_type_SDDP_S {

  dblAccuracy = dbl_par_type_S::dblLastAlgPar ,
  ///< accuracy for declaring a solution optimal
  /**< The accuracy \f$ \epsilon \f$ of the stopping test: the iterations
   * stop when \f$ | \underline{z} - \bar{z} | \le \epsilon | \bar{z} | \f$,
   * and compute() returns kOK when, besides, or alternatively,
   * \f$ | \underline{z} - \bar{z} | \le
   *     \epsilon \max\{ 1 , \underline{z} \} \f$; the latter is a
   * relative accuracy for a backward value \f$ \underline{z} \ge 1 \f$
   * and an absolute one, \f$ | \underline{z} - \bar{z} | \le \epsilon
   * \f$, below 1 (zero and negative values included). See #intNStepConv
   * for the details. The default value for dblAccuracy is 1.0e-4. */

  dblLastAlgPar
  ///< first allowed new double parameter for derived classes
  /**< Convenience value for easily allow derived classes to extend
   * the set of double algorithmic parameters. */

 };  // end( dbl_par_type_SDDP_S )

/*--------------------------------------------------------------------------*/
 /// public enum for the string algorithmic parameters
 /** Public enum describing the different types of algorithmic
  * parameters of "string" type that the SDDPSolver has, besides those
  * defined in Solver. The value strLastAlgPar is provided so that the
  * list can be easily further extended by derived classes. */

 enum str_par_type_SDDP_S {

  strRegressorsFilename = str_par_type_S::strLastAlgPar ,
  ///< name of the file that will store regressors
  /**< Name of the binary archive (of the Geners library used by StOpt) in
   * which StOpt writes, at the beginning of every compute(), the meshes of
   * the regression of every stage [see #vintMeshDiscretization], and from
   * which it reads them in the passes; it is written also when the mesh is
   * empty (one cell). It is a work file of StOpt, not an output for the
   * user, and it is prefixed by #strDirOUT. The default value is
   * "regressors.sddp". */

  strCutsFilename ,
  ///< name of the file that will store the cuts
  /**< Name of the binary archive in which StOpt writes the cuts that it
   * computes in the backward passes and reads them back in the next passes;
   * it is a work file of StOpt, rewritten by every compute(), which the
   * SDDPSolver copies into the PolyhedralFunctions of the SDDPBlock. It is
   * not the file of the future cost functions for the user, which is
   * #strOutputFile. It is prefixed by #strDirOUT. The default value is
   * "cuts.sddp". */

  strVisitedStatesFilename ,
  ///< name of the file that will store the visited states
  /**< Name of the binary archive in which StOpt writes the states visited
   * by the forward passes, at which the next backward pass computes the
   * cuts; it is a work file of StOpt, rewritten by every compute(), and it
   * is prefixed by #strDirOUT. The default value is
   * "visited_states.sddp". */

  strInnerBC ,
  ///< name of the file containing the default BlockConfig for the inner Block
  /**< Name of the file containing the default BlockConfig that will be
   * applied to the inner Block of each BendersBFunction. By default, this is
   * empty. */

  strInnerBSC ,
  ///< name of the file containing the default BlockSolverConfig for inner
  ///< Block
  /**< Name of the file containing the default BlockSolverConfig that will be
   * applied to the inner Block of each BendersBFunction. By default, this is
   * empty. */

  strOutputFile ,
  ///< name of the file to which the future cost functions will be output
  /**< Name of the file to which the approximations to the future cost
   * functions are output, in one of the two formats described in
   * SDDPBlock::serialize_cuts(): netCDF if the filename has a ".nc4" or
   * ".nc" extension, the historical CSV one otherwise (so that, e.g., the
   * customary "cuts.txt" keeps producing the same CSV as it always has).
   * See #intOutputFrequency for controlling if and when these
   * approximations are output. By default, the name of this file is empty,
   * which means that the future cost functions will not be output. */

  strStateFile ,
  ///< name of the file in which the SDDPSolverState will be serialized
  /**< Name of the file in which the SDDPSolverState will be serialized. See
   * #intOutputFrequency for controlling if and when these approximations are
   * output. By default, the name of this file is empty, which means that no
   * state will be serialized. */

  strRandomCutsFile ,
  ///< name of the file to which the random cuts will be output
  /**< A random cut is a cut associated with a particular scenario. This
   * parameter indicates the name of the file to which the random cuts will be
   * output. See #intOutputFrequency for controlling if and when the random
   * cuts are output. See serialize_random_cuts() for a description of the
   * format of the output file. By default, the name of this file is empty,
   * which means that the random cuts are not output (and not stored). */

  strFilenameSuffix ,
  ///< suffix to be added to a filename every other iteration
  /**< This is the suffix that will be added to a non-empty filename (given by
   * #strOutputFile, #strStateFile, and #strRandomCutsFile) every other
   * iteration in which a file output is performed (see
   * #intOutputFrequency). This parameter can be useful, for instance, if this
   * Solver is running on an unreliable system, which may crash while the
   * output is being performed. By using a suffix, at least some not so old
   * data will be available. For instance, suppose that #intOutputFrequency >
   * 0, #strStateFile = "state.nc4", and #strFilenameSuffix = ".0". Then,
   * the first time the State is serialized, it will be serialized in the
   * file called "state.nc4". The second time, it will be serialized into
   * "state.nc4.0". The third time it will be serialized again into
   * "state.nc4" and so on. By default, this is empty. */

  strSubSolverLogFilePrefix ,
  ///< prefix of the names of the files for the logs of the sub-Solvers
  /**< Prefix of the names of the files in which the logs of the sub-Solvers
   * will be output. For instance, suppose this prefix is "logfile-". Then, if
   * the SDDPBlock has a single sub-Block at each stage, the log of the
   * sub-Solver associated with time instant t will be output into a file
   * called "logfile-t". If the SDDPBlock has n > 1 sub-Blocks at each stage,
   * then the log of the sub-Solver associated with time instant t and i-th
   * sub-Block at stage t will be output into a file called "logfile-t-i". By
   * default, this is empty. */

  strDirOUT,
  ///< prefix of the paths of every file written
  /**< A string put, as it is, in front of the name of every file that the
   * SDDPSolver writes: the three work files of StOpt (#strRegressorsFilename,
   * #strCutsFilename, #strVisitedStatesFilename), the outputs
   * #strOutputFile, #strStateFile and #strRandomCutsFile, and the logs of
   * the sub-Solvers (#strSubSolverLogFilePrefix). No separator is added,
   * hence a directory must be given with its final "/" (e.g., "out/");
   * the directory is not created. By default it is empty, and the files are
   * written in the current directory. */

  strLastAlgPar
  ///< first allowed new string parameter for derived classes
  /**< Convenience value for easily allow derived classes
   * to extend the set of string algorithmic parameters. */

 };  // end( str_par_type_SDDP_S )

/*--------------------------------------------------------------------------*/
 /// public enum for the vector-of-int parameters
 /** Public enum describing the different algorithmic parameters of
  * vector-of-int type that SDDPSolver has in addition to these of
  * Solver. The value vintLastAlgPar is provided so that the list can be
  * easily further extended by derived classes. */

 enum vint_par_type_SDDP_S {

  vintMeshDiscretization = vint_par_type_S::vintLastAlgPar ,
  ///< number of meshes in each direction
  /**< The number of cells of the mesh of the regression of StOpt in each
   * direction of the simulation particle, i.e., of the random data of a
   * stage as the ScenarioSimulator gives them to StOpt: if not empty, its
   * size must be the dimension of the particle (or compute() throws
   * std::logic_error), and its i-th entry \f$ m_i \f$ splits the range of
   * the i-th component into \f$ m_i \f$ intervals, which StOpt chooses
   * with about the same number of particles in each, hence the particles
   * into \f$ \prod_i m_i \f$ cells (at the first stage, one cell). The
   * cuts are then conditional: those of each cell are computed by a local
   * linear regression on the particles of the cell (StOpt's
   * LocalLinearRegressionForSDDP), and in a forward pass the
   * PolyhedralFunction of a stage gets the cuts of the cell of the current
   * particle, which replace all those added by StOpt (the cuts
   * that were there before compute() are kept). If empty (the default),
   * there is no regression: the cuts are the averages over the scenarios of
   * the backward pass, which is right for stage-wise independent random
   * data, and every PolyhedralFunction accumulates all the cuts found [see
   * "The method and its sources" in the general notes]. */

  vintRepresentativePoolSize ,
  ///< Per-stage pool sizes for the representative scenario subset
  /**< Per-stage refinement of #intRepresentativePoolSize for a
   * :MultiStageScenarioGenerator attached to the SDDPBlock. If
   * non-empty, the vector must have size get_stage_number() and the
   * t-th component is used as the representative-pool size for
   * stage t: set_Block() loops init_representative_pool( sizes[t] )
   * + View::descend() through all stages.
   *
   * If empty (the default), this parameter is ignored and
   * #intRepresentativePoolSize is consulted instead. If the attached
   * generator is single-stage, this parameter must be empty
   * (otherwise set_Block() throws). */

  vintLastAlgPar
  ///< first allowed new vector-of-int parameter for derived classes
  /**< Convenience value for easily allow derived classes to extend the set of
   * vector-of-int parameters. */

 };  // end( vint_par_type_SDDP_S )

/*--------------------------------------------------------------------------*/
 /// public enum for the vector-of-double parameters
 /** Public enum describing the different algorithmic parameters of
  * vector-of-double type that SDDPSolver has in addition to these of
  * Solver. The value vdblLastAlgPar is provided so that the list can be
  * easily further extended by derived classes. */

 enum vdbl_par_type_SDDP_S {

  vdblLastStageCuts = vdbl_par_type_S::vdblLastAlgPar ,
  ///< the cuts to be used at the last stage
  /**< The parameter for setting the cuts to be used at the last time
  * instant. Each cut is represented by a vector whose size is equal to m + 1,
  * where m is the number of state variables. The first m elements of a cut
  * are the coefficients for the state variables and the last element is the
  * constant term of that cut. The vector #vdblLastStageCuts can store
  * multiple cuts and its size must be a multiple of m + 1. If it is non-empty
  * and has size k * (m + 1), then it contains k cuts and the i-th cut is
  * given by the elements between the indices i * ( m + 1 ) and ( i + 1 ) * (
  * m + 1 ) - 1. By default, this vector is empty. */

  vdblInitialState ,
  ///< the initial state for the first stage problem
  /**< The parameter for setting the initial state, i.e., the initial state to
   * be considered in the subproblem of the first stage. The size of this
   * vector must be equal to the size of the initial state and the i-th
   * element in this vector will be the value of the i-th initial state
   * variable of the first stage subproblem. If this vector is empty, no
   * initial state is set for the first stage problem. By default, this vector
   * is empty. */

  vdblScenarioLipschitz ,
  ///< the constants of the scenarios for moving the cuts
  /**< The constants \f$ L^-_g \f$ and \f$ L^+_g \f$ of the random data
   * groups \f$ g \f$ of the sub-scenarios [see SDDPBlock] by which the
   * cuts are moved when the scenarios change and #intCutsOnChange is 1: a
   * decrease (increase) by one unit of an entry of group \f$ g \f$ of a
   * sub-scenario cannot decrease, for a minimization (increase, for a
   * maximization), the optimal value of the problem of the stage by more
   * than \f$ L^-_g \f$ (\f$ L^+_g \f$). With \f$ G \f$ groups (one,
   * the whole sub-scenario, if the SDDPBlock defines none), the vector has
   * either 2G entries, \f$ L^-_g \f$ and \f$ L^+_g \f$ of each group in
   * turn, or G entries, each both \f$ L^-_g \f$ and \f$ L^+_g \f$, or
   * one entry, which is all of them. A negative entry says that no such
   * constant is known: a change of an entry in that direction makes the
   * amount infinite. See "Cuts after a change of the scenarios" in the notes
   * of the class. By default, this vector is empty, which is the same as
   * a single negative entry. */

  vdblLastAlgPar
  ///< first allowed new vector-of-double parameter for derived classes
  /**< Convenience value for easily allow derived classes to extend the set of
   * vector-of-double parameters. */

 };  // end( vdbl_par_type_SDDP_S )

/*--------------------------------------------------------------------------*/
/*------------------------------- FRIENDS ----------------------------------*/
/*--------------------------------------------------------------------------*/

 friend class SDDPOptimizer;
 friend class SDDPSolverState;

/** @} ---------------------------------------------------------------------*/
/*--------------------- PUBLIC METHODS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/
/*---------------- CONSTRUCTING AND DESTRUCTING SDDPSolver -----------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing SDDPSolver
 *  @{ */

 /// constructor
 SDDPSolver( void ) {

  v_events.resize( max_event_number() );

  // Set the parameters to their default values

  set_default_parameters();

  // SDDPOptimizer

  sddp_optimizer = std::make_shared< SDDPOptimizer >( this );
 }

/*--------------------------------------------------------------------------*/

 /// destructor
 virtual ~SDDPSolver() {
  delete f_inner_block_config;
  delete f_inner_block_solver_config;
  delete f_get_var_solution_config;
  delete f_get_dual_solution_config;
 }

/*--------------------------------------------------------------------------*/

 void set_Block( Block * block ) override;

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 using Solver::set_par;  // restore the hidden overloaded methods
 using Solver::get_int_par;
 using Solver::get_dbl_par;
 using Solver::get_str_par;
 using Solver::get_vint_par;
 using Solver::get_vdbl_par;

 /// set a given integer (int) numerical parameter
 /** Set a given integer (int) numerical parameter. Besides
  * considering the integer parameters defined in #int_par_type_S,
  * this function also accepts the following parameters:
  *
  * - #intMaxIter
  *
  * - #intNStepConv
  *
  * - #intPrintTime
  *
  * - #intNbSimulCheckForConv
  *
  * - #intNbSimulBackward
  *
  * - #intNbSimulForward
  *
  * - #intFirstStageScenarioId
  *
  * - #intForwardSimulatorSeed
  *
  * - #intForwardSolverIndex
  *
  * - #intBackwardSolverIndex
  *
  * - #intCutsOnChange
  *
  * - #intAcceptStop
  *
  * Please refer to the #int_par_type_SDDP_S enumeration for a
  * detailed description of each of them.
  *
  * @param par A parameter to be set.
  *
  * @param value The value for the given parameter.
  */

 void set_par( const idx_type par , const int value ) override {
  switch( par ) {
   case( intMaxIter ): maximum_number_iterations = value; return;
   case( intNStepConv ): convergence_frequency = value; return;
   case( intPrintTime ): print_cpu_time = value; return;
   case( intNbSimulCheckForConv ):
    number_simulations_for_convergence = value; return;
   case( intNbSimulBackward ):
    sddp_optimizer->set_number_simulations_backward( value ); return;
   case( intNbSimulForward ):
    sddp_optimizer->set_number_simulations_forward( value ); return;
   case( intLogVerb ): log_verbosity = value; return;
   case( intOutputFrequency ): output_frequency = value; return;
   case( intFirstStageScenarioId ):
    first_stage_scenario_index = value; return;
   case( intForwardSimulatorSeed ):
    sddp_optimizer->set_forward_seed( value ); return;
   case( intRepresentativePoolSize ):
    representative_pool_size = value; return;
   case( intForwardSolverIndex ):
    f_forward_Solver_index = value; return;
   case( intBackwardSolverIndex ):
    f_backward_Solver_index = value; return;
   case( intCutsOnChange ):
    if( ( value < 0 ) || ( value > 2 ) )
     throw( std::invalid_argument( "SDDPSolver::set_par: intCutsOnChange "
                                   "must be 0, 1 or 2, not " +
                                   std::to_string( value ) ) );
    f_cuts_on_change = value; return;
   case( intAcceptStop ):
    if( ( value < 0 ) || ( value > 1 ) )
     throw( std::invalid_argument( "SDDPSolver::set_par: intAcceptStop "
                                   "must be 0 or 1, not " +
                                   std::to_string( value ) ) );
    f_accept_stop = value; return;
  }
  Solver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set a given float (double) numerical parameter
 /** Set a given float (double) numerical parameter. Besides
  * considering the integer parameters defined in #dbl_par_type_S,
  * this function also accepts the following parameters:
  *
  * - #dblAccuracy
  *
  * Please refer to the #dbl_par_type_SDDP_S enumeration for a
  * detailed description of each of them.
  *
  * @param par A parameter to be set.
  *
  * @param value The value for the given parameter.
  */

 void set_par( const idx_type par , const double value ) override {
  if( par == dblAccuracy ) {
   accuracy = value;
   return;
  }
  Solver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set a given string parameter
 /** Set a given string parameter. Besides considering the integer
  * parameters defined in #str_par_type_S, this function also accepts
  * the following parameters:
  *
  * - #strRegressorsFilename
  *
  * - #strCutsFilename
  *
  * - #strVisitedStatesFilename
  *
  * - #strInnerBC
  *
  * - #strInnerBSC
  *
  * - #strOutputFile
  *
  * - #strStateFile
  *
  * - #strRandomCutsFile
  *
  * - #strFilenameSuffix
  *
  * - #strSubSolverLogFilePrefix
  *
  * - #strDirOUT [""]: path where results are written
  *
  * Please refer to the #str_par_type_SDDP_S enumeration for a
  * detailed description of each of them.
  *
  * @param par A parameter to be set.
  *
  * @param value The value for the given parameter.
  */

 void set_par( const idx_type par , const std::string & value ) override {
  switch( par ) {
   case( strRegressorsFilename ): regressors_filename = value; return;
   case( strCutsFilename ): cuts_filename = value; return;
   case( strVisitedStatesFilename ): visited_states_filename = value; return;
   case( strInnerBC ): f_inner_block_config_filename = value; return;
   case( strInnerBSC ): f_inner_block_solver_config_filename = value; return;
   case( strOutputFile ): f_output_filename = value; return;
   case( strStateFile ): f_state_filename = value; return;
   case( strRandomCutsFile ): f_random_cuts_filename = value; return;
   case( strFilenameSuffix ): f_filename_suffix = value; return;
   case( strDirOUT): f_dir_out_pathname = value; return;
   case( strSubSolverLogFilePrefix ): {
    f_sub_solver_filename_prefix = value;
    return;
   }
  }
  Solver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the vector-of-int parameters of SDDPSolver
 /** Set a given vector-of-int parameter. Besides considering the vector-of-int
  * parameters defined in #vint_par_type_S, this function also accepts the
  * following parameters:
  *
  * - #vintMeshDiscretization
  *
  * Please refer to the #vint_par_type_SDDP_S enumeration for a detailed
  * description of each of them.
  *
  * @param par A parameter to be set.
  *
  * @param value The value for the given parameter.
  */

 void set_par( idx_type par , std::vector< int > && value ) override {
  if( par == vintMeshDiscretization ) {
   mesh_discretization = value;
   return;
  }
  if( par == vintRepresentativePoolSize ) {
   representative_pool_size_vec = value;
   return;
  }
  Solver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the vector-of-double parameters of SDDPSolver
 /** Set a given vector-of-double parameter. Besides considering the
  * vector-of-double parameters defined in #vdbl_par_type_S, this function
  * also accepts the following parameters:
  *
  * - #vdblLastStageCuts
  *
  * - #vdblInitialState
  *
  * - #vdblScenarioLipschitz
  *
  * Please refer to the #vdbl_par_type_SDDP_S enumeration for a detailed
  * description of each of them.
  *
  * @param par A parameter to be set.
  *
  * @param value The value for the given parameter.
  */

 void set_par( idx_type par , std::vector< double > && value ) override {
  switch( par ) {
   case( vdblLastStageCuts ): last_stage_cuts = value; return;
   case( vdblInitialState ): initial_state = value; return;
   case( vdblScenarioLipschitz ): f_scenario_lipschitz = value; return;
  }
  Solver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

 /// set the whole set of parameters of this SDDPSolver in one blow
 /** This method sets the whole set of parameters of this SDDPSolver in one
  * blow using a ComputeConfig object.
  *
  * Besides considering all the parameters of an SDDPSolver, it can also be
  * used to configure the inner Block of every BendersBFunction by means of
  * the extra Configuration (ComputeConfig::f_extra_Configuration). If the
  * pointer to the extra Configuration is not nullptr, it can be any of the
  * following:
  *
  * - a pointer to a BlockConfig, which will be used to configure the inner
  *   Block of the BendersBFunction at every stage;
  *
  * - a pointer to a BlockSolverConfig, which will be used to configure the
  *   Solver of the inner Block of the BendersBFunction at every stage;
  *
  * - a pointer to a SimpleConfiguration< std::vector< Configuration * > >.
  *
  * In the last case, the first element of the vector, if present, must be
  * either nullptr or a pointer to a BlockConfig. The second element, if
  * present, must be either nullptr or a pointer to a BlockSolverConfig. These
  * will be used to configure the inner Block of the BendersBFunction at every
  * stage and their Solver. The third element, if present, must be either
  * nullptr or a pointer to a Configuration. This Configuration will be used
  * to retrieve the Solution from the inner Block of the BendersBFunction, at
  * every stage, after it is solved. This Configuration will be passed to
  * get_var_solution() of the inner Solver. The relevant part of the Solution
  * of the inner Block is the values of the active Variables of the
  * PolyhedralFunction. Thus, this Configuration can be used to specify that
  * only that portion of the Solution should be retrieved. Finally, the
  * fourth element, if present, must be either nullptr or a pointer to a
  * Configuration. This Configuration will be used to retrieve the dual
  * Solution from the inner Block of the BendersBFunction, at every stage,
  * after it is solved: it is given to the BendersBFunction as both its
  * "get_dual_solution" and "get_dual_solution_partial" Configurations [see
  * BendersBFunction::set_ComputeConfig()], which pass it to
  * get_dual_solution() of the inner Solver when a linearization is computed
  * or stored. The relevant part of the dual Solution of the inner Block
  * is that of the constraints the BendersBFunction handles, and this
  * Configuration can be used to specify that only that portion of it should
  * be retrieved; if it is not there, or nullptr, the whole dual Solution is
  * retrieved. Elements missing at the end of the vector are taken as
  * nullptr.
  *
  * If the extra Configuration is not any of the specified above, an exception
  * is thrown.
  *
  * Here, we are assuming that the same Configuration can be applied to the
  * inner Block of the BendersBFunction at all stages. However, in principle,
  * the inner Block of the BendersBFunction at different stages could require
  * different Configuration. If this case ever happens, the implementation of
  * this method should be adapted to take it into consideration.
  *
  * If the given pointer to the ComputeConfig \p scfg is nullptr, then the
  * Configuration of this SDDPSolver is reset to its default one.
  *
  * It is important to notice that every Configuration provided by \p scfg is
  * cloned (see Configuration::clone()) and, therefore, the caller is
  * responsible for destroying all these Configuration and the Configuration
  * pointed by \p scfg.
  *
  * @param scfg a pointer to a ComputeConfig. */

 void set_ComputeConfig( const ComputeConfig *scfg = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// returns the ComputeConfig of the SDDPSolver, with its extra
 /** Returns the ComputeConfig of the SDDPSolver as
  * ThinComputeInterface::get_ComputeConfig() does, and also its extra
  * Configuration, in the form set_ComputeConfig() reads: a
  * SimpleConfiguration< std::vector< Configuration * > > with clones of the
  * BlockConfig and of the BlockSolverConfig of the inner Blocks of the
  * BendersBFunction and of the Configuration given to get_var_solution()
  * and get_dual_solution() of their Solver, each nullptr if there is none;
  * there is no extra Configuration if none of them is there. Thus another
  * SDDPSolver (or ParallelSDDPSolver) given this ComputeConfig configures
  * the inner Blocks as this one does. */

 ComputeConfig * get_ComputeConfig( bool all = false ,
                                    ComputeConfig * ocfg = nullptr )
  const override;

/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters of the SDDPSolver
 *  @{ */

 /// get the number of int parameters
 /** Get the number of int parameters.
  *
  * @return The number of int parameters. */

 idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastAlgPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get the number of double parameters
 /** Get the number of double parameters.
  *
  * @return The number of double parameters. */

 idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastAlgPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get the number of string parameters
 /** Get the number of string parameters.
  *
  * @return The number of string parameters. */

 idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastAlgPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get the number of vector-of-int parameters
 /** Get the number of vector-of-int  parameters.
  *
  * @return The number of vector-of-int parameters. */

 idx_type get_num_vint_par( void ) const override {
  return( idx_type( vintLastAlgPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get the number of vector-of-double parameters
 /** Get the number of vector-of-double  parameters.
  *
  * @return The number of vector-of-double parameters. */

 idx_type get_num_vdbl_par( void ) const override {
  return( idx_type( vdblLastAlgPar ) );
  }

/*--------------------------------------------------------------------------*/
 /// get the default value of an int parameter
 /** Get the default value of the int parameter with given index.  Please see
  * the #int_par_type_SDDP_S and #int_par_type_S enumerations for a detailed
  * explanation of the possible parameters. This function returns the
  * following values depending on the desired parameter:
  *
  * - #intNStepConv: 1
  *
  * - #intPrintTime: 1
  *
  * - #intNbSimulCheckForConv: 1
  *
  * - #intNbSimulBackward: given by
  *   SDDPOptimizer::get_dflt_number_simulations_backward()
  *
  * - #intNbSimulForward: 1
  *
  * - #intLogVerb: 0
  *
  * - #intOutputFrequency: 0
  *
  * - #intFirstStageScenarioId: 0
  *
  * - #intForwardSimulatorSeed: 93645
  *
  * - #intRepresentativePoolSize: -1
  *
  * - #intForwardSolverIndex: 0
  *
  * - #intBackwardSolverIndex: 0
  *
  * - #intCutsOnChange: 2
  *
  * - #intAcceptStop: 0
  *
  * For any other parameter, see Solver::get_dflt_int_par().
  *
  * @param par The parameter whose default value is desired.
  *
  * @return The default value of the given parameter. */

 int get_dflt_int_par( const idx_type par ) const override {
  switch( par ) {
   case( intNStepConv ): return( 1 );
   case( intPrintTime ): return( 1 );
   case( intNbSimulCheckForConv ): return( 1 );
   case( intNbSimulBackward ):
    return( sddp_optimizer->get_dflt_number_simulations_backward() );
   case( intNbSimulForward ): return( 1 );
   case( intLogVerb ): return( 0 );
   case( intOutputFrequency ): return( 0 );
   case( intFirstStageScenarioId ): return( 0 );
   case( intForwardSimulatorSeed ): return( 93645 );
   case( intRepresentativePoolSize ): return( -1 );
   case( intForwardSolverIndex ): return( 0 );
   case( intBackwardSolverIndex ): return( 0 );
   case( intCutsOnChange ): return( 2 );
   case( intAcceptStop ): return( 0 );
   }
  return( Solver::get_dflt_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get the default value of a double parameter
 /** Get the default value of the double parameter with given index.
  * Please see the #dbl_par_type_SDDP_S and #dbl_par_type_S
  * enumerations for a detailed explanation of the possible
  * parameters.
  *
  * @param par The parameter whose default value is desired.
  *
  * @return The default value of the given parameter. */

 double get_dflt_dbl_par( const idx_type par ) const override {
  if( par == dblAccuracy ) return( 1.0e-4 );
  return( Solver::get_dflt_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get the default value of a string parameter
 /** Get the default value of the string parameter with given index.
  * Please see the #str_par_type_SDDP_S and #str_par_type_S
  * enumerations for a detailed explanation of the possible
  * parameters.
  *
  * @param par The parameter whose default value is desired.
  *
  * @return The default value of the given parameter. */

 const std::string & get_dflt_str_par( const idx_type par ) const override {
  static const std::vector< std::string > default_values =
   { "regressors.sddp" , "cuts.sddp" , "visited_states.sddp" ,
     "", "" , "" , "" , "" , "" , "" ,"" };

  if( par >= str_par_type_S::strLastAlgPar && par < strLastAlgPar )
   return( default_values[ par - str_par_type_S::strLastAlgPar ] );

  return( Solver::get_dflt_str_par( par ) );
  }

/*--------------------------------------------------------------------------*/
 /// get the default value of a vector-of-int parameter
 /** Get the default value of the vector-of-int parameter with given index.
  * Please see the #vint_par_type_SDDP_S and #vint_par_type_S enumerations for
  * a detailed explanation of the possible parameters. This function returns
  * the following values depending on the desired parameter:
  *
  * - #vintMeshDiscretization: an empty vector
  *
  * - #vintRepresentativePoolSize: an empty vector
  *
  * For any other parameter, see Solver::get_dflt_vint_par().
  *
  * @param par The parameter whose default value is desired.
  *
  * @return The default value of the given parameter. */

 const std::vector< int > & get_dflt_vint_par( const idx_type par )
  const override {
  const static std::vector< int > empty;

  if( par == vintMeshDiscretization ) return( empty );
  if( par == vintRepresentativePoolSize ) return( empty );

  return( Solver::get_dflt_vint_par( par ) );
  }

/*--------------------------------------------------------------------------*/
 /// get the default value of a vector-of-double parameter
 /** Get the default value of the vector-of-double parameter with given index.
  * Please see the #vdbl_par_type_SDDP_S and #vdbl_par_type_S enumerations for
  * a detailed explanation of the possible parameters. This function returns
  * the following values depending on the desired parameter:
  *
  * - #vdblLastStageCuts: an empty vector
  *
  * - #vdblInitialState: an empty vector
  *
  * - #vdblScenarioLipschitz: an empty vector
  *
  * For any other parameter, see Solver::get_dflt_vdbl_par().
  *
  * @param par The parameter whose default value is desired.
  *
  * @return The default value of the given parameter. */

 const std::vector< double > & get_dflt_vdbl_par( const idx_type par )
  const override {
  const static std::vector< double > empty;
  if( par == vdblLastStageCuts || par == vdblInitialState ||
      par == vdblScenarioLipschitz )
   return( empty );

  return( Solver::get_dflt_vdbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/
 /// get a specific integer (int) numerical parameter
 /** Get a specific integer (int) numerical parameter. Please see the
  * #int_par_type_SDDP_S and #int_par_type_S enumerations for a
  * detailed explanation of the possible parameters.
  *
  * @param par The parameter whose value is desired.
  *
  * @return The value of the given parameter. */

 int get_int_par( const idx_type par ) const override {
  switch( par ) {
   case( intMaxIter ): return( maximum_number_iterations );
   case( intNStepConv ): return( convergence_frequency );
   case( intPrintTime ): return( print_cpu_time );
   case( intNbSimulCheckForConv ):
    return( number_simulations_for_convergence );
   case( intNbSimulBackward ):
    return( sddp_optimizer->get_number_simulations_backward() );
   case( intNbSimulForward ):
    return( sddp_optimizer->get_number_simulations_forward() );
   case( intLogVerb ): return( log_verbosity );
   case( intOutputFrequency ): return( output_frequency );
   case( intFirstStageScenarioId ): return( first_stage_scenario_index );
   case( intForwardSimulatorSeed ):
    return( sddp_optimizer->get_forward_seed() );
   case( intRepresentativePoolSize ): return( representative_pool_size );
   case( intForwardSolverIndex ): return( f_forward_Solver_index );
   case( intBackwardSolverIndex ): return( f_backward_Solver_index );
   case( intCutsOnChange ): return( f_cuts_on_change );
   case( intAcceptStop ): return( f_accept_stop );
   }
  return( Solver::get_dflt_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get a specific float (double) numerical parameter
 /** Get a specific float (double) numerical parameter. Please see the
  * #dbl_par_type_SDDP_S and #dbl_par_type_S enumerations for a
  * detailed explanation of the possible parameters.
  *
  * @param par The parameter whose value is desired.
  *
  * @return The value of the given parameter. */

 double get_dbl_par( const idx_type par ) const override {
  if( par == dblAccuracy )
   return( accuracy );
  return( get_dflt_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get a specific string numerical parameter
 /** Get a specific string numerical parameter. Please see the
  * #str_par_type_SDDP_S and #str_par_type_S enumerations for a
  * detailed explanation of the possible parameters.
  *
  * @param par The parameter whose value is desired.
  *
  * @return The value of the given parameter. */

 const std::string & get_str_par( const idx_type par ) const override {
  switch( par ) {
   case( strRegressorsFilename ): return( regressors_filename );
   case( strCutsFilename ): return( cuts_filename );
   case( strVisitedStatesFilename ): return( visited_states_filename );
   case( strInnerBC ): return( f_inner_block_config_filename );
   case( strInnerBSC ): return( f_inner_block_solver_config_filename );
   case( strOutputFile ): return( f_output_filename );
   case( strStateFile ): return( f_state_filename );
   case( strRandomCutsFile ): return( f_random_cuts_filename );
   case( strFilenameSuffix ): return( f_filename_suffix );
   case( strSubSolverLogFilePrefix ): return( f_sub_solver_filename_prefix );
   case( strDirOUT ): return( f_dir_out_pathname );
   }
  return( Solver::get_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get a specific vector-of-int parameter
 /** Get a specific vector-of-int parameter. Please see the
  * #vint_par_type_SDDP_S and #vint_par_type_S enumerations for a detailed
  * explanation of the possible parameters.
  *
  * @param par The parameter whose value is desired.
  *
  * @return The value of the given parameter. */

 const std::vector< int > & get_vint_par( const idx_type par )
  const override {
  if( par == vintMeshDiscretization )
   return( mesh_discretization );
  if( par == vintRepresentativePoolSize )
   return( representative_pool_size_vec );
  return( Solver::get_vint_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get a specific vector-of-double parameter
 /** Get a specific vector-of-double parameter. Please see the
  * #vdbl_par_type_SDDP_S and #vdbl_par_type_S enumerations for a detailed
  * explanation of the possible parameters.
  *
  * @param par The parameter whose value is desired.
  *
  * @return The value of the given parameter. */

 const std::vector< double > & get_vdbl_par( const idx_type par )
  const override {
  switch( par ) {
   case( vdblLastStageCuts ): return( last_stage_cuts );
   case( vdblInitialState ): return( initial_state );
   case( vdblScenarioLipschitz ): return( f_scenario_lipschitz );
   }
  return( Solver::get_vdbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the index of the int parameter with given string \p name
 /** This method takes a string, which is assumed to be the name of an int
  * parameter, and returns its index, i.e., the integer value that can be
  * used in [set/get]_par() to set/get it. The method is given a void
  * implementation (throwing exception), rather than being pure virtual, so
  * that derived classes not having any int parameter do not have to bother
  * with implementing it.
  *
  * @param name The name of the parameter.
  *
  * @return The index of the parameter with the given \p name. */

 idx_type int_par_str2idx( const std::string & name ) const override {
  if( name == "intNStepConv" ) return( intNStepConv );
  if( name == "intPrintTime" ) return( intPrintTime );
  if( name == "intNbSimulCheckForConv" ) return( intNbSimulCheckForConv );
  if( name == "intNbSimulBackward" ) return( intNbSimulBackward );
  if( name == "intNbSimulForward" ) return( intNbSimulForward );
  if( name == "intOutputFrequency" ) return( intOutputFrequency );
  if( name == "intFirstStageScenarioId" ) return( intFirstStageScenarioId );
  if( name == "intForwardSimulatorSeed" ) return( intForwardSimulatorSeed );
  if( name == "intRepresentativePoolSize" )
   return( intRepresentativePoolSize );
  if( name == "intForwardSolverIndex" ) return( intForwardSolverIndex );
  if( name == "intBackwardSolverIndex" ) return( intBackwardSolverIndex );
  if( name == "intCutsOnChange" ) return( intCutsOnChange );
  if( name == "intAcceptStop" ) return( intAcceptStop );
  return( Solver::int_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the index of the double parameter with given string name
 /** This method takes a string, which is assumed to be the name of a double
  * parameter, and returns its index, i.e., the integer value that can be
  * used in [set/get]_par() to set/get it.
  *
  * @param name The name of the parameter.
  *
  * @return The index of the parameter with the given \p name. */

 idx_type dbl_par_str2idx( const std::string & name ) const override {
  if( name == "dblAccuracy" ) return( dblAccuracy );
  return( Solver::dbl_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the index of the string parameter with given string name
 /** This method takes a string, which is assumed to be the name of a string
  * parameter, and returns its index, i.e., the integer value that can be
  * used in [set/get]_par() to set/get it.
  *
  * @param name The name of the parameter.
  *
  * @return The index of the parameter with the given \p name. */

 idx_type str_par_str2idx( const std::string & name ) const override {
  if( name == "strRegressorsFilename" ) return( strRegressorsFilename );
  if( name == "strCutsFilename" ) return( strCutsFilename );
  if( name == "strVisitedStatesFilename" ) return( strVisitedStatesFilename );
  if( name == "strInnerBC" ) return( strInnerBC );
  if( name == "strInnerBSC" ) return( strInnerBSC );
  if( name == "strOutputFile" ) return( strOutputFile );
  if( name == "strStateFile" ) return( strStateFile );
  if( name == "strRandomCutsFile" ) return( strRandomCutsFile );
  if( name == "strFilenameSuffix" ) return( strFilenameSuffix );
  if( name == "strSubSolverLogFilePrefix" )
   return( strSubSolverLogFilePrefix );
  if( name == "strDirOUT" ) return( strDirOUT );
  return( Solver::str_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the index of the vector-of-int parameter with given string name
 /** This method takes a string, which is assumed to be the name of a
  * vector-of-int parameter, and returns its index, i.e., the integer value
  * that can be used in [set/get]_par() to set/get it.
  *
  * @param name The name of the parameter.
  *
  * @return The index of the parameter with the given \p name. */

 idx_type vint_par_str2idx( const std::string & name ) const override {
  if( name == "vintMeshDiscretization" ) return( vintMeshDiscretization );
  if( name == "vintRepresentativePoolSize" )
   return( vintRepresentativePoolSize );
  return( Solver::vint_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the index of the vector-of-double parameter with given str. name
 /** This method takes a string, which is assumed to be the name of a
  * vector-of-double parameter, and returns its index, i.e., the double value
  * that can be used in [set/get]_par() to set/get it.
  *
  * @param name The name of the parameter.
  *
  * @return The index of the parameter with the given \p name. */

 idx_type vdbl_par_str2idx( const std::string & name ) const override {
  if( name == "vdblLastStageCuts" ) return( vdblLastStageCuts );
  if( name == "vdblInitialState" ) return( vdblInitialState );
  if( name == "vdblScenarioLipschitz" ) return( vdblScenarioLipschitz );
  return( Solver::vdbl_par_str2idx( name ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the string name of the int parameter with given index
 /** This method takes an int parameter index, i.e., the integer value that
  * can be used in [set/get]_par() [see above] to set/get it, and returns its
  * "string name".
  *
  * @param idx The index of the parameter.
  *
  * @return The name of the parameter with the given index \p idx. */

 const std::string & int_par_idx2str( const idx_type idx ) const override {
  static const std::vector< std::string > parameter_names =
   { "intNStepConv", "intPrintTime", "intNbSimulCheckForConv" ,
     "intNbSimulBackward" , "intNbSimulForward" , "intOutputFrequency" ,
     "intFirstStageScenarioId" , "intForwardSimulatorSeed" ,
     "intRepresentativePoolSize" , "intForwardSolverIndex" ,
     "intBackwardSolverIndex" , "intCutsOnChange" , "intAcceptStop" };

  if( idx >= int_par_type_S::intLastAlgPar && idx < intLastAlgPar )
   return( parameter_names[ idx - int_par_type_S::intLastAlgPar ] );

  return( Solver::int_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the string name of the double parameter with given index
 /** This method takes a double parameter index, i.e., the integer value that
  * can be used in [set/get]_par() [see above] to set/get it, and returns its
  * "string name".
  *
  * @param idx The index of the parameter.
  *
  * @return The name of the parameter with the given index \p idx. */

 const std::string & dbl_par_idx2str( const idx_type idx ) const override {
  static const std::string dblAccuracy_name = "dblAccuracy";
  if( idx == dblAccuracy ) return( dblAccuracy_name );
  return( Solver::dbl_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the string name of the string parameter with given index
 /** This method takes a string parameter index, i.e., the integer value that
  * can be used in [set/get]_par() [see above] to set/get it, and returns its
  * "string name".
  *
  * @param idx The index of the parameter.
  *
  * @return The name of the parameter with the given index \p idx. */

 const std::string & str_par_idx2str( const idx_type idx ) const override {
  static const std::vector< std::string > parameter_names =
   { "strRegressorsFilename", "strCutsFilename", "strVisitedStatesFilename" ,
     "strInnerBC" , "strInnerBSC" , "strOutputFile" , "strStateFile" ,
     "strRandomCutsFile", "strFilenameSuffix" , "strSubSolverLogFilePrefix",
     "strDirOUT" };

  if( idx >= str_par_type_S::strLastAlgPar && idx < strLastAlgPar )
   return( parameter_names[ idx - str_par_type_S::strLastAlgPar ] );

  return( Solver::str_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the string name of the vector-of-int parameter with given index
 /** This method takes a vector-of-int parameter index, i.e., the integer
  * value that can be used in [set/get]_par() [see above] to set/get it, and
  * returns its "string name".
  *
  * @param idx The index of the parameter.
  *
  * @return The name of the parameter with the given index \p idx. */

 const std::string & vint_par_idx2str( const idx_type idx ) const override {
  static const std::vector< std::string > parameter_names =
   { "vintMeshDiscretization" , "vintRepresentativePoolSize" };
  if( idx >= vint_par_type_S::vintLastAlgPar && idx < vintLastAlgPar )
   return( parameter_names[ idx - vint_par_type_S::vintLastAlgPar ] );
  return( Solver::vint_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the name of the vector-of-double parameter with given index
 /** This method takes a vector-of-double parameter index, i.e., the double
  * value that can be used in [set/get]_par() [see above] to set/get it, and
  * returns its "string name".
  *
  * @param idx The index of the parameter.
  *
  * @return The name of the parameter with the given index \p idx. */

 const std::string & vdbl_par_idx2str( const idx_type idx ) const override {
  static const std::vector< std::string > parameter_names =
   { "vdblLastStageCuts" , "vdblInitialState" , "vdblScenarioLipschitz" };
  if( idx >= vdbl_par_type_S::vdblLastAlgPar && idx < vdblLastAlgPar )
   return( parameter_names[ idx - vdbl_par_type_S::vdblLastAlgPar ] );
  return( Solver::vdbl_par_idx2str( idx ) );
  }

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR EVENTS HANDLING -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Set event handlers
 *
 *  SDDPSolver manages the following events:
 *
 * - eEverykIteration, called just after a new forward pass begins.
 *
 * Events have to be set with set_event_handler() for them to be called.
 * @{ */

 /// register a new event handler, returning its id
 /** The new event handler is added at the back of v_events[ type ]. As the &&
  * tells, the event handler becomes property of the SDDPSolver, which is
  * completely OK if, as one expects, it is defined via a lambda function. The
  * method returns a unique id for the handler, which can (and must) be later
  * used to remove the handler before it becomes invalid. Note that the
  * handler is type-specific, i.e., two event handlers of different types can
  * have the same id; in other words, the "real" id is the pair ( type , id
  * ). An exception is thrown if the SDDPSolver is not capable of handling
  * this type or event for whatever reason, among which that it has exhausted
  * the available maximum number of event handlers slots for the given
  * type. */

 EventID set_event_handler( int type , EventHandler && event ) override {
  if( type != eEverykIteration )
   throw( std::invalid_argument( "SDDPSolver:set_event_handler: unsupported "
                                 "event type " + std::to_string( type ) ) );

  if( v_events[ type ].size() > std::numeric_limits< EventID >::max() )
   throw( std::invalid_argument(
                   "SDDPSolver:set_event_handler: too many event "
                   "handlers for type" + std::to_string( type ) ) );

  EventID id = v_events[ type ].size();
  v_events[ type ].push_back( std::move( event ) );

  return( id ) ;
 }

/*--------------------------------------------------------------------------*/

 /// unregister an existing event handler
 /** Removes the event handler with the given id from the list of those
  * registered for the given type. If there is no event handler with the given
  * id for the given type, exception will be thrown. */
 void reset_event_handler( int type , EventID id ) override;

/*--------------------------------------------------------------------------*/

 /// returns the maximum number of event types supported by the SDDPSolver
 [[nodiscard]] virtual EventID max_event_number() const override {
  return( e_last_event_type );
 }

/** @} ---------------------------------------------------------------------*/
/*------------ METHODS FOR HANDLING THE State OF THE SDDPSolver ------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the State of the SDDPSolver
 *  @{ */

 State * get_State( void ) const override;

/*--------------------------------------------------------------------------*/

 void put_State( const State & state ) override;

/*--------------------------------------------------------------------------*/

 void put_State( State && state ) override;

/*--------------------------------------------------------------------------*/

 void serialize_State( netCDF::NcGroup & group ,
                       const std::string & sub_group_name = "" )
  const override;

/*--------------------------------------------------------------------------*/

 /// serialize the State of this SDDPSolver
 /** This function serializes the State of this SDDPSolver in the file with
  * the given name. If \p filename is empty, then no operation is performed.
  *
  * @param filename The name of the file in which the State of this SDDPSolver
  *        will be serialized. */

 void serialize_State( const std::string & filename ) const;

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Solving the model encoded by the current Block
 *  @{ */

 /// (try to) solve the model encoded in the SDDPBlock
 /**
  */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
 /// adds a Modification, an SDDPBlockMod being remembered apart
 /** An SDDPBlockMod [see SDDPBlock::set_scenarios()] is not queued with the
  * others, where a later NBModification would erase it, but remembered
  * until the next compute(), which reads the scenarios again and handles the
  * cuts as #intCutsOnChange says; any other Modification goes to
  * Solver::add_Modification(). */

 void add_Modification( sp_Mod & mod ) override {
  if( std::dynamic_pointer_cast< const SDDPBlockMod >( mod ) ) {
   if( ! f_no_Mod )
    f_scenarios_changed = true;
   }
  else
   Solver::add_Modification( mod );
  }

/*--------------------------------------------------------------------------*/
 /// the weights of the Block of the stages are applied
 /** The problems of the stages are solved by their own Solver, which apply
  * the weights of the Objective and the constraints weights [see
  * Block::set_objective_weight() and Block::set_constraints_weight()] or
  * refuse them, and are read as they are at each compute(), as for any
  * other change of their data: a weight, and a change of it, is then what
  * those Solver make of it. */

 [[nodiscard]] bool handles_weight_change( void ) const override {
  return( true );
  }

 [[nodiscard]] bool handles_constraints_weight( void ) const override {
  return( true );
  }

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the found solutions (if any)
 * @{ */

 /// this function has an empty implementation (and thus does nothing)
 /** This function has an empty implementation (and thus does nothing). The
  * solution produced by the SDDPSolver is in the form of cuts to the
  * PolyhedralFunction of the SDDPBlock. These cuts are added during
  * compute() and therefore no task needs to be performed here. */

 void get_var_solution( Configuration *solc = nullptr ) override { }

/*--------------------------------------------------------------------------*/

 double get_lb( void ) override;

/*--------------------------------------------------------------------------*/

 double get_ub( void ) override;

/*--------------------------------------------------------------------------*/

 double get_backward_value( void ) const {
  return( backward_value );
 }

/*--------------------------------------------------------------------------*/

 double get_forward_value( void ) const {
  return( forward_value );
 }

/*--------------------------------------------------------------------------*/

 /// output the future cost functions
 /** This function outputs the approximations to the future cost functions to
  * the file with the given name. If \p filename is empty, then no operation
  * is performed.
  *
  * @param filename The name of the file to which the functions will be
  *        output. */

 void output_future_cost_functions( const std::string & filename ) const;

/*--------------------------------------------------------------------------*/

 /// output the cuts and the SDDPSolverState to files
 /** This function outputs the approximations to the future cost functions (if
  * #strOutputFile is non-empty) and the random cuts (if #strRandomCutsFile is
  * non-empty), and serializes the SDDPSolverState (if #strStateFile is
  * non-empty). If #strFilenameSuffix is non-empty, then it is added to the
  * filename every other iteration that this function is called. */

 void file_output() const;

/** @} ---------------------------------------------------------------------*/
/*------------ METHODS FOR READING THE DATA OF THE SDDPSolver --------------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the state of the SDDPSolver
 *  @{ */

/*--------------------------------------------------------------------------*/

 /// returns the number of iterations performed in the last call to compute()
 /** This function returns the number of iterations performed by the solver
  * during the last call to compute().
  *
  * @return The number of iterations performed by the solver during the last
  *         call to compute(). */

 int get_number_iterations_performed() const {
  return( number_iterations_performed );
 }

/*--------------------------------------------------------------------------*/
 /// returns the number of problems of the stages solved by the last compute()
 /** This function returns the number of problems of the stages that the last
  * call to compute() has solved in the forward passes (those that check the
  * convergence included) if \p forward is true, in the backward passes
  * otherwise.
  *
  * @param forward Whether the forward or the backward passes are counted.
  *
  * @return The number of problems solved in those passes. */

 long get_number_solves( bool forward ) const {
  return( f_num_solves[ forward ? 1 : 0 ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the number of cuts taken at a limit by the last compute()
 /** This function returns the number of problems of the stages that the
  * backward passes of the last call to compute() have taken the cut of
  * although their Solver had stopped at its limit on the iterations or on
  * the time [see #intAcceptStop]. Since SMS++ 0.9.0.
  *
  * @return The number of such cuts. */

 long get_number_accepted_stops( void ) const {
  return( f_num_accepted_stops );
  }

/*--------------------------------------------------------------------------*/
 /// returns the amounts by which the cuts were last moved
 /** This function returns the amount by which the last change of the
  * scenarios handled with #intCutsOnChange == 1 has moved the cuts of the
  * PolyhedralFunction of each stage t < get_time_horizon() - 1 [see "Cuts
  * after a change of the scenarios" in the notes of the class], an infinite
  * one if they have been removed, and an empty vector if no change has been
  * handled in this way.
  *
  * @return The amounts by which the cuts were last moved. */

 const std::vector< double > & get_cuts_shift( void ) const {
  return( f_cuts_shift );
  }

/*--------------------------------------------------------------------------*/
 /// returns the numbers of cuts moved and removed by the last change
 /** This function returns the number of the cuts of the PolyhedralFunctions
  * (of all the stages and sub-Blocks, the random cuts not included) that the
  * last change of the scenarios handled with #intCutsOnChange > 0 has moved
  * (the first element) and removed (the second).
  *
  * @return The numbers of cuts moved and removed. */

 const std::array< Index , 2 > & get_cuts_change( void ) const {
  return( f_cuts_changed );
  }

/*--------------------------------------------------------------------------*/

 /// returns the time horizon of the problem associated with the SDDPBlock
 /** This function returns the time horizon of the problem associated with the
  * SDDPBlock with which this SDDPSolver is attached.
  *
  * @return The time horizon of the problem associated with the SDDPBlock. */

 SDDPBlock::Index get_time_horizon() const;

/*--------------------------------------------------------------------------*/

/// returns the solution associated with the subproblem at the given stage
/** This function returns the solution of the subproblem associated with the
 * given \p stage, which is part of the state variables of the next stage.
 * An integer state Variable whose value is within 1e-5 of an integer, the
 * largest default integrality tolerance of the MILP solvers, gets that
 * integer: the Solver of the stage gives it integer up to its tolerance,
 * and the next stage has to start from the state itself, e.g., a binary
 * one for the Lagrangian cuts of SDDiP, whose dual of the copy at a state
 * a tolerance away from a binary one may have no finite value and steep
 * cuts. A value farther from an integer, as that of a stage whose
 * integrality is relaxed, is kept.
 *
 * @param stage The stage whose solution is required.
 *
 * @return The array containing the solution of the subproblem at the given
 *         stage. */

 template< class T = Eigen::ArrayXd >
 T get_solution( SDDPBlock::Index stage ,
                 SDDPBlock::Index sub_block_index ) const;

/*--------------------------------------------------------------------------*/

 /// returns the index of the scenario for the first stage (if any)
 /** The first stage problem may not have any scenario associated with it. In
  * this case, this function returns Inf< Index >(). Otherwise, it returns the
  * index of the scenario that must be considered in the first stage.
  *
  * @return The index of the scenario to be considered in the first stage (if
  *         any). */

 Index get_first_stage_scenario_index() const {
  if( first_stage_scenario_index < 0 )
   return( Inf< Index >() );
  return( first_stage_scenario_index );
 }

/*--------------------------------------------------------------------------*/
 /// indicates whether random cuts must be stored
 /** A random cut is a cut associated with a particular scenario. This
  * function indicates whether the random cuts that are produced must be
  * stored in the SDDPBlock.
  *
  * @return true if and only if random cuts must be stored in the
  *         SDDPBlock. */

 bool store_random_cuts() const {
  return( ! f_random_cuts_filename.empty() );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/
 /// returns a pointer to the BendersBFunction associated with the given stage
 /** This function returns a pointer to the BendersBFunction associated with
  * the given \p stage, which must be an integer between 0 and
  * get_time_horizon() - 1.
  *
  * @param stage An index between 0 and get_time_horizon() - 1. */

 BendersBFunction * get_benders_function( SDDPBlock::Index stage ,
                                          SDDPBlock::Index sub_block_index )
  const;

/*--------------------------------------------------------------------------*/
 /// returns true if a valid mesh discretization has been provided

 bool mesh_provided( void ) const {
  return( ( ! mesh_discretization.empty() ) &&
          std::all_of( mesh_discretization.begin() ,
                       mesh_discretization.end() ,
                       []( auto i ) { return( i > 0 ); } ) );
  }

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED CLASSES ----------------------------*/
/*--------------------------------------------------------------------------*/

 class SDDPOptimizer : public StOpt::OptimizerSDDPBase {

 public:

  /// constructor taking a pointer to an SDDPSolver
  /** Constructs an SDDPOptimizer associated with the given SDDPSolver.
   *
   * @param solver A pointer to an SDDPSolver. This parameter is optional and
   *        its default value is nullptr. */

  SDDPOptimizer( SDDPSolver * solver = nullptr ) {
   sddp_solver = solver;
   simulator_backward = std::make_shared< ScenarioSimulator >( true );
   simulator_forward = std::make_shared< ScenarioSimulator >( false );
   }

/*--------------------------------------------------------------------------*/
  /// prepares this SDDPOptimizer for another call to the StOpt SDDP solver
  /** This function prepares this SDDPOptimizer for another call to the StOpt
   * SDDP solver. This function must be called within SDDPSolver::compute()
   * before StOpt is invoked. */

  virtual void reset( void ) {
   current_iteration = 0;
   previous_pass_was_backward = false;
   }

/*--------------------------------------------------------------------------*/

  Eigen::ArrayXd oneStepBackward( const StOpt::SDDPCutOptBase & sddp_cut ,
   const std::tuple< std::shared_ptr< Eigen::ArrayXd > , int , int > & state ,
   const Eigen::ArrayXd & particle , const int & simulation_id ,
   const Index scenario_index , const bool scenario_must_be_set ,
   const Index sub_block_index ) const;

/*--------------------------------------------------------------------------*/

  Eigen::ArrayXd oneStepBackward( const StOpt::SDDPCutOptBase & p_linCut,
   const std::tuple< std::shared_ptr< Eigen::ArrayXd >, int, int > & p_aState,
   const Eigen::ArrayXd & p_particle, const int & p_isample) const override;

/*--------------------------------------------------------------------------*/

  double oneStepForward( const Eigen::ArrayXd & particle ,
                         Eigen::ArrayXd & state ,
                         Eigen::ArrayXd & state_to_store ,
                         const StOpt::SDDPCutOptBase & sddp_cut ,
                         const int & simulation_id ,
                         const Index scenario_index ,
                         const bool scenario_must_be_set ,
                         const Index sub_block_index ) const;

/*--------------------------------------------------------------------------*/

  double oneStepForward( const Eigen::ArrayXd &p_aParticle ,
                         Eigen::ArrayXd &p_state ,
                         Eigen::ArrayXd &p_stateToStore ,
                         const StOpt::SDDPCutOptBase &p_linCut ,
                         const int &p_isimu ) const override;

/*--------------------------------------------------------------------------*/
  /// updates this SDDPOptimizer for a new stage
  /** This function updates this SDDPOptimizer for a new stage. The \p date
   * and \p date_next parameters have different meanings in the backward and
   * forward steps:
   *
   * - In a backward step, the optimization subproblem that must be solved is
   *   that associated with the stage \p date_next. The parameter \p date
   *   indicates, therefore, the previous stage.
   *
   * - In a forward step, the optimization subproblem that must be solved is
   *   that associated with the stage \p date. The parameter \p date_next
   *   indicates, therefore, the next stage.
   *
   *   We assume that the given arguments correspond to consecutive stages,
   *   i.e., \p date_next == \p date + 1. Moreover, we assume that -1 <= \p
   *   date < T, where T is the time horizon. Also, the following conditions
   *   should hold:
   *
   * -# -1 <= \p date <= T - 2 for any backward step;
   *
   * -#  0 <= \p date <= T - 1 for any forward step.
   *
   * @param date A stage.
   *
   * @param date_next Another stage. */

  void updateDates( const double & date, const double & date_next ) override;

/*--------------------------------------------------------------------------*/
  /// returns an initial state for the subproblem at the given stage
  /** This function must return an initial state for the optimization
   * subproblem associated with the given date. If the given date is t, then
   * the optimization subproblem associated with time t has variables x_t and
   * depends on the state (x_{t-1}, w_{t-1}^{dep}). Thus, this function must
   * return an array containing values for x_{t-1} and w_{t-1}^{dep}. Notice
   * that the subvector w_{t-1}^{dep} is only present in the state if some
   * random variables of the subproblem associated with time t depend on the
   * random variables w_{t-1}^{dep} of the subproblem at stage t-1.
   *
   * @param stage The stage for which an initial state must be provided.
   *
   * @return An initial state for the optimization subproblem associated with
   *         the given stage. */

  Eigen::ArrayXd oneAdmissibleState( const double & stage ) override;

/*--------------------------------------------------------------------------*/
  /// return the size of the state vector
  /** This function returns the size of the state vector. It assumes
   * that the states of all stages have the same size. If the state
   * at a time t is given by (x_t, w_t^{dep}), then this function
   * should return the size of x_t plus the size of w_t^{dep}.
   *
   * @return The size of the state vector. */

  int getStateSize( void ) const override;

/*--------------------------------------------------------------------------*/
  /// returns the simulator for the backward pass
  /** This function returns the simulator that is used during the
   * backward pass.
   *
   * @return The simulator associated with the backward pass. */

  std::shared_ptr< StOpt::SimulatorSDDPBase >getSimulatorBackward( void )
   const override { return( simulator_backward ); }

/*--------------------------------------------------------------------------*/
  /// returns the simulator for the forward pass
  /** This function returns the simulator that is used during the forward
   * pass.
   *
   * @return The simulator associated with the forward pass. */

  std::shared_ptr< StOpt::SimulatorSDDPBase >getSimulatorForward( void )
   const override { return( simulator_forward ); }

/*--------------------------------------------------------------------------*/
  /// set the SDDPSolver with which this SDDPOptimizer will be associated
  /** This method is used to set the (pointer to the) SDDPSolver with which
   * this SDDPOptimizer will be associated.
   *
   * @param solver A pointer to an SDDPSolver. */

  void set_solver( SDDPSolver * solver ) { sddp_solver = solver; }

/*--------------------------------------------------------------------------*/
  /// install scenarios into both backward / forward simulators
  /** Templated on the source type, so that callers may pass either a
   * ScenarioSet (the scenarios stored in the SDDPBlock) or an SDDPBlock
   * (whose scenarios come from an attached ScenarioGenerator, through the
   * cache of the SDDPBlock). The source must expose the minimal interface
   * documented on ScenarioSimulator::set_scenarios(). */

  template< typename Src >
  void set_scenarios( const Src & src ) {
   simulator_backward->set_scenarios( src );
   simulator_forward->set_scenarios( src );

   if( simulator_backward->getNbSimul() == 0 )
    simulator_backward->set_number_simulations
     ( get_dflt_number_simulations_backward() );

   if( simulator_forward->getNbSimul() == 0 )
    simulator_forward->set_number_simulations( 1 );
   }

/*--------------------------------------------------------------------------*/

  int get_number_simulations_backward( void ) const {
   return( simulator_backward->getNbSimul() );
   }

/*--------------------------------------------------------------------------*/

  int get_number_simulations_forward( void ) const {
   return( simulator_forward->getNbSimul() );
   }

/*--------------------------------------------------------------------------*/

  int get_number_simulations( bool backward ) const {
   if( backward )
    return( get_number_simulations_backward() );
   return( get_number_simulations_forward() );
   }

/*--------------------------------------------------------------------------*/

  void set_number_simulations_backward( int number_simulations ) {
   simulator_backward->set_number_simulations( number_simulations );
   }

/*--------------------------------------------------------------------------*/

  void set_number_simulations_forward( int number_simulations ) {
   simulator_forward->set_number_simulations( number_simulations );
   }

/*--------------------------------------------------------------------------*/

  void set_forward_seed( int seed ) { simulator_forward->set_seed( seed ); }

/*--------------------------------------------------------------------------*/

  int get_forward_seed( void ) const {
   return( simulator_forward->get_seed() );
   }

/*--------------------------------------------------------------------------*/

  int get_dflt_number_simulations_backward( void ) const {
   return( get_number_scenarios() );
   }

/*--------------------------------------------------------------------------*/
  /// returns the number of scenarios among which the simulations are drawn

  int get_number_scenarios( void ) const {
   return( simulator_backward->get_number_scenarios() );
   }

/*--------------------------------------------------------------------------*/
/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
  /// returns the current stage for a backward pass

  Index get_current_backward_stage( void ) const { return( date_next ); }

/*--------------------------------------------------------------------------*/
  /// returns the current stage for a forward pass

  Index get_current_forward_stage( void ) const { return( date ); }

/*--------------------------------------------------------------------------*/
  /// returns the index of the backward scenario associated with simulation_id
  /** This function returns the index of the backward scenario associated with
   * the given \p simulation_id.
   *
   * @param simulation_id The index of a simulation, which must be an integer
   *        between 0 and get_number_simulations_backward() - 1.
   *
   * @return The index of the backward scenario associated with the given \p
   *         simulation_id. */

  Index get_backward_scenario_index( Index simulation_id ) const {
   if( get_current_backward_stage() == 0 )
    return( sddp_solver->get_first_stage_scenario_index() );
   return( simulator_backward->get_scenario_index( simulation_id ) );
   }

/*--------------------------------------------------------------------------*/
  /// returns the index of the forward scenario associated with simulation_id
  /** This function returns the index of the forward scenario associated with
   * the given \p simulation_id.
   *
   * @param simulation_id The index of a simulation, which must be an integer
   *        between 0 and get_number_simulations_forward() - 1.
   *
   * @return The index of the forward scenario associated with the given \p
   *         simulation_id. */

  Index get_forward_scenario_index( Index simulation_id ) const {
   if( get_current_forward_stage() == 0 )
    return( sddp_solver->get_first_stage_scenario_index() );
   return( simulator_forward->get_scenario_index( simulation_id ) );
   }

/*--------------------------------------------------------------------------*/
  /// returns the index of the scenario associated with simulation_id
  /** This function returns the index of the scenario associated with the
   * given \p simulation_id. If backward is true, then it returns the backward
   * scenario index associated with \p simulation_id. Otherwise, it returns
   * the forward scenario index associated with \p simulation_id.
   *
   * @param simulation_id The index of a simulation, which must be an integer
   *        between 0 and get_number_simulations( backward ) - 1.
   *
   * @param backward Indicates whether the desired scenario index is
   *        associated with the backward simulator.
   *
   * @return The index of the forward scenario associated with the given \p
   *         simulation_id. */

  Index get_scenario_index( Index simulation_id , bool backward ) const {
   if( backward )
    return( get_backward_scenario_index( simulation_id ) );
   return( get_forward_scenario_index( simulation_id ) );
   }

/*--------------------------------------------------------------------------*/

  Index get_num_sub_blocks_per_stage( void ) const {
   return( static_cast< SDDPBlock * >( sddp_solver->f_Block )->
    get_num_sub_blocks_per_stage() );
   }

/*--------------------------------------------------------------------------*/
  /// returns the pointer to a PolyhedralFunction
  /** This function returns a pointer to the i-th PolyhedralFunction of a
   * sub-Block of the given \p stage.
   *
   * @param stage A number between 0 and get_time_horizon() - 1.
   *
   * @param i If there are more than one PolyhedralFunction per sub-Block, this
   *        parameter informs the index of the desired PolyhedralFunction at
   *        the given \p stage.
   *
   * @param sub_block_index The index of the sub-Block, which must be an
   *        integer between 0 and get_num_sub_blocks_per_stage() - 1.
   *
   * @return A pointer to the i-th PolyhedralFunction of the given \p stage. */

  PolyhedralFunction * get_polyhedral_function( Index stage , Index i = 0 ,
                                                Index sub_block_index = 0 )
   const {
   return( static_cast< SDDPBlock * >( sddp_solver->f_Block )
           ->get_polyhedral_function( stage , i , sub_block_index ) );
   }

/*--------------------------------------------------------------------------*/

  bool mesh_provided() const { return( sddp_solver->mesh_provided() ); }

/*--------------------------------------------------------------------------*/

  int get_output_frequency() const { return( sddp_solver->output_frequency ); }

/*--------------------------------------------------------------------------*/

  double date;
  double date_next;
  std::shared_ptr< ScenarioSimulator > simulator_forward;
  std::shared_ptr< ScenarioSimulator > simulator_backward;

  /// the number of the current iteration
  mutable int current_iteration = 0;

  /// indicates whether the previous pass was backward
  mutable bool previous_pass_was_backward = false;

  SDDPSolver * sddp_solver;

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/

  /// checks if the linearization is correct
  void check_linearization( double objective_value , double alpha , double gy ,
                            const Eigen::ArrayXd & linearization ,
                            Index sub_block_index ) const;

/*--------------------------------------------------------------------------*/

 };   // end( class SDDPOptimizer )

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS ----------------------------*/
/*--------------------------------------------------------------------------*/

 /// Initial state
 /** The initial state at the beginning of the simulation. */
 std::vector< double > initial_state;

 /// Number of meshes in each direction
 /** This vector stores the mesh discretization in each direction. The i-th
  * component of this vector contains the number of meshes (number of steps)
  * at direction i. */
 std::vector< int > mesh_discretization;

 /// Pool size for the representative scenario subset
 /** Storage for the #intRepresentativePoolSize algorithmic parameter. See
  * the comments on that parameter for the meaning and the dispatch rules
  * applied in set_Block(). */
 int representative_pool_size;

 /// Per-stage pool sizes for the representative scenario subset
 /** Storage for the #vintRepresentativePoolSize algorithmic parameter.
  * Refer to the docstring of that parameter for the per-stage dispatch
  * applied in set_Block(). */
 std::vector< int > representative_pool_size_vec;

 /// The cuts to be used at the last time instant
 /** This vector stores the cuts to be used at the last time instant. Each cut
  * is represented by a vector whose size is equal to m + 1, where m is the
  * number of state variables. The m first elements of a cut are the
  * coefficients for the state variables and the last element is the constant
  * of that cut. The vector #last_stage_cuts can store multiple cuts and its
  * size must be a multiple of m + 1. If it is non-empty and has size k * (m +
  * 1), then it contains k cuts and the i-th cut is given by the elements
  * between the indices i * ( m + 1 ) and ( i + 1 ) * ( m + 1 ) - 1. */
 std::vector< double > last_stage_cuts;

 /// Number of iterations performed by the method
 /** Number of iterations performed by the method at the last call of
  * compute(). */
 int number_iterations_performed;

 /// Accuracy achieved by the method
 /** Accuracy achieved by the method at the last call to compute(),
  * which is given by
  *
  * | backwardValue - forwardValue | / forwardValue
  *
  * where backwardValue is the value of the last backward pass and
  * forwardValueForConv is the value obtained in the forward pass
  * when checking for convergence.
  */
 double accuracy_achieved;

 /// It indicates the level of verbosity of the log
 int log_verbosity = 0;

 /// Index of the scenario to be considered at the first stage
 int first_stage_scenario_index;

 /// Index of the Solver of the inner Blocks used in the forward step
 int f_forward_Solver_index = 0;

 /// Index of the Solver of the inner Blocks used in the backward step
 int f_backward_Solver_index = 0;

 /// Name of the file in which regressors will be stored
 std::string regressors_filename;

 /// Name of the file in which the cuts will be stored
 std::string cuts_filename;

 /// Name of the file in which the visited states will be stored
 std::string visited_states_filename;

 /// Name of the file to which the future cost functions are output
 std::string f_output_filename;

 /// Prefix for the name of the file in which the State is saved
 std::string f_state_filename;

 /// Prefix for the name of the file to which the random cuts are output
 std::string f_random_cuts_filename;

 /// The path where to write the results
 std::string f_dir_out_pathname = "";

 /// The suffix to be added to an output filename every other iteration
 std::string f_filename_suffix = "";

 /// It indicates whether a suffix must be added to an output filename
 /** This variable indicates whether a suffix must be added to the name of an
  * output file (e.g., the file containing the future cost functions or the
  * file containing an SDDPSolverState). If this variable is false, then the
  * name of the file will be the given one (#f_output_filename for the future
  * cost functions and #f_state_filename for the SDDPSolverState). If this
  * variable is true, then #f_filename_suffix will be added to the name of the
  * file every other iteration in which the output is performed. */
 mutable bool f_add_suffix = false;

 /// Prefix of the names of the files for the logs of the sub-Solvers
 std::string f_sub_solver_filename_prefix = "";

 /// Name of the default BlockConfig file for the inner Blocks
 std::string f_inner_block_config_filename;

 /// Name of the default BlockSolverConfig file for the inner Blocks
 std::string f_inner_block_solver_config_filename;

 /// Default BlockConfig for the inner Blocks
 BlockConfig * f_inner_block_config = nullptr;

 /// Default BlockSolverConfig for the inner Blocks
 BlockSolverConfig * f_inner_block_solver_config = nullptr;

 /// Configuration to be passed to get_var_solution() of the inner Solver
 Configuration * f_get_var_solution_config = nullptr;

 /// Configuration to be passed to get_dual_solution() of the inner Solver
 Configuration * f_get_dual_solution_config = nullptr;

 /// Maximum number of iterations that the method should perform
 int maximum_number_iterations;

 /** Frequency in which the convergence check is performed. The
  * convergence is checked every "convergence_frequency" steps of the
  * method. See the comments about the intNStepConv parameter for
  * more details. */
 int convergence_frequency;

 /** Indicates whether the CPU time spent at each backward and
  * forward steps should be printed. */
 bool print_cpu_time;

 /** The number of simulations (number of forward passes called) when
  * we have to check the convergence by comparing the outcome given
  * by the forward pass and the one given by the backward pass. */
 int number_simulations_for_convergence;

 /// The frequency in which the future cost functions are output
 int output_frequency;

 /// Periodicity of eEverykIteration events
 int f_handle_events_every_k_iter;

 /** Relative accuracy for declaring a solution optimal. See the
  * comments about the dblAccuracy parameter for more details. */
 double accuracy;

 /// Status returned by compute()
 int status = kUnEval;

 /// Pointer to the SDDPOptimizer
 std::shared_ptr< SDDPOptimizer > sddp_optimizer;

#ifdef USE_MPI
 /// MPI communicator
 /** A function to set it could be implemented, but, for now, it is just the
  * default communicator. */
 boost::mpi::communicator mpi_communicator;
#endif

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// add cuts to the sub-Block at the given stage
 /** This function adds cuts to the sub-Block with index \p sub_block_index at
  * the given \p stage.
  *
  * @param cuts An Eigen::ArrayXXd containing the cuts to be added. It must be
  *        a matrix with as many columns as there are cuts to be added and the
  *        number of rows must be equal to one plus the number of Variable
  *        defined in the BendersBlock associated with stage \p stage.
  *
  * @param stage The stage at which cuts should be updated, which must be an
  *        integer between 0 and get_time_horizon() - 1.
  *
  * @param sub_block_index The index of the sub-Block, which must be an
  *        integer between 0 and get_num_sub_blocks_per_stage() - 1. */

 void add_cuts( const Eigen::ArrayXXd & cuts , SDDPBlock::Index stage ,
                SDDPBlock::Index sub_block_index ) const;

/*--------------------------------------------------------------------------*/

 void set_state( const Eigen::ArrayXd & state , SDDPBlock::Index stage ,
                 SDDPBlock::Index  sub_block_index ) const;

/*--------------------------------------------------------------------------*/

 void set_scenario( SDDPBlock::Index scenario_id , SDDPBlock::Index stage ,
                    SDDPBlock::Index sub_block_index ) const;

/*--------------------------------------------------------------------------*/

 void process_outstanding_Modification();

/*--------------------------------------------------------------------------*/
 /// reads the scenarios of the SDDPBlock into #f_seen_scenarios

 void read_scenarios( void );

/*--------------------------------------------------------------------------*/
 /// handles a change of the scenarios as #intCutsOnChange says

 void handle_scenario_change( void );

/*--------------------------------------------------------------------------*/
 /// solves the sub-Block associated with the given stage
 /** This function solves the sub-Block with index \p sub_block_index at the
  * given \p stage.
  *
  * @param stage A stage between 0 and get_time_horizon() - 1.
  *
  * @param sub_block_index The index of the sub-Block, which must be an
  *        integer between 0 and get_num_sub_blocks_per_stage() - 1. */

 double solve( SDDPBlock::Index stage , SDDPBlock::Index sub_block_index ,
               bool is_forward );

/*--------------------------------------------------------------------------*/
 /// sets the parameters of the SDDPSolver to their default values
 /** This function sets the parameters of the SDDPSolver to their default
  * values. */

 void set_default_parameters() {

  // int

  maximum_number_iterations = get_dflt_int_par( intMaxIter );
  convergence_frequency = get_dflt_int_par( intNStepConv );
  print_cpu_time = get_dflt_int_par( intPrintTime );
  number_simulations_for_convergence =
   get_dflt_int_par( intNbSimulCheckForConv );
  output_frequency = get_dflt_int_par( intOutputFrequency );
  first_stage_scenario_index = get_dflt_int_par( intFirstStageScenarioId );
  representative_pool_size = get_dflt_int_par( intRepresentativePoolSize );
  f_cuts_on_change = get_dflt_int_par( intCutsOnChange );
  f_accept_stop = get_dflt_int_par( intAcceptStop );

  // double

  accuracy = get_dflt_dbl_par( dblAccuracy );

  // string

  regressors_filename = get_dflt_str_par( strRegressorsFilename );
  cuts_filename = get_dflt_str_par( strCutsFilename );
  visited_states_filename = get_dflt_str_par( strVisitedStatesFilename );
  f_inner_block_config_filename = get_dflt_str_par( strInnerBC );
  f_inner_block_solver_config_filename = get_dflt_str_par( strInnerBSC );
  f_output_filename = get_dflt_str_par( strOutputFile );
  f_state_filename = get_dflt_str_par( strStateFile );
  f_random_cuts_filename = get_dflt_str_par( strRandomCutsFile );
  f_dir_out_pathname = get_dflt_str_par( strDirOUT );
  f_filename_suffix = get_dflt_str_par( strFilenameSuffix );
  f_sub_solver_filename_prefix = get_dflt_str_par( strSubSolverLogFilePrefix );
  f_handle_events_every_k_iter = Solver::get_dflt_int_par( intEverykIt );

  // vector of int

  mesh_discretization = get_dflt_vint_par( vintMeshDiscretization );
  representative_pool_size_vec =
   get_dflt_vint_par( vintRepresentativePoolSize );

  // vector of double

  last_stage_cuts = get_dflt_vdbl_par( vdblLastStageCuts );
  initial_state = get_dflt_vdbl_par( vdblInitialState );
  f_scenario_lipschitz = get_dflt_vdbl_par( vdblScenarioLipschitz );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE FIELDS ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the value of the last backward pass
 double backward_value;

 /// the value obtained during the forward pass when checking for convergence
 double forward_value;

 /// the number of cuts already present at each stage when compute() is called
 std::vector< Index > number_initial_cuts;

 /// what is done of the cuts when the scenarios change [see intCutsOnChange]
 int f_cuts_on_change = 2;

 /// the constants of the random data groups [see vdblScenarioLipschitz]
 std::vector< double > f_scenario_lipschitz;

 /// whether an SDDPBlockMod has come since the scenarios were last read
 std::atomic< bool > f_scenarios_changed = false;

 /// the sub-scenarios that the cuts are valid for, by stage and scenario
 std::vector< std::vector< std::vector< double > > > f_seen_scenarios;

 /// the amount by which the cuts of each stage were last moved
 std::vector< double > f_cuts_shift;

 /// the numbers of the cuts last moved and removed [see get_cuts_change()]
 std::array< Index , 2 > f_cuts_changed = { 0 , 0 };

 /// the numbers of problems of the stages solved by the last compute()
 std::array< std::atomic< long > , 2 > f_num_solves = { 0 , 0 };

 /// whether a backward pass takes the cut at a limit [see intAcceptStop]
 int f_accept_stop = 0;

 /// the cuts taken at a limit by the last compute() [see intAcceptStop]
 std::atomic< long > f_num_accepted_stops = 0;

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };   // end( class SDDPSolver )

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS SDDPSolverState --------------------------*/
/*--------------------------------------------------------------------------*/
/// class to describe the "internal state" of an SDDPSolver
/** Derived class from State to describe the "internal state" of an
 * SDDPSolver. An SDDPSolverState is formed by the data that characterizes the
 * cuts associated with each stage. For each stage t, the data of the
 * PolyhedralFunction associated with that stage that is relevant are the
 * following:
 *
 * - the cuts (a.k.a. rows) present in the PolyhedralFunction;
 *
 * - the global lower bound (if it is convex; upper bound if it is concave) on
 *   the value of the PolyhedralFunction;
 *
 * - the "verse" of the PolyhedralFunction, i.e., if it is convex or
 *   concave. */

class SDDPSolverState : public State
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

public:

/*------------- CONSTRUCTING AND DESTRUCTING SDDPSolverState ---------------*/

 /// constructor, doing everything
 /** Constructor of SDDPSolverState. If a pointer to an SDDPSolver is
  * provided, then it immediately copies its "internal state". If nullptr is
  * passed (as by default), then an "empty" SDDPSolverState is constructed
  * that can only be filled by calling deserialize(). */

 SDDPSolverState( const SDDPSolver * solver = nullptr );

/*--------------------------------------------------------------------------*/
 /// de-serialize an SDDPSolverState out of a netCDF::NcGroup
 /** De-serialize an SDDPSolverState out of the given netCDF::NcGroup; see
  * SDDPSolverState::serialize() for a description of the format.
  *
  * @param group The netCDF::NcGroup out of which this SDDPSolverState will be
  *        de-serialized. */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/
 ///< destructor

 virtual ~SDDPSolverState() { }

/*---------- METHODS DESCRIBING THE BEHAVIOR OF A SDDPSolverState ----------*/

 /// read this SDDPSolverState out of the given SDDPBlock
 /** Fills this SDDPSolverState with the cuts of the given SDDPBlock, i.e.,
  * the rows (besides the global bound and the "verse") of the
  * PolyhedralFunction of (the first sub-Block of) each stage. */

 void read( const SDDPBlock * sddp_block );

/*--------------------------------------------------------------------------*/
 /// write this SDDPSolverState into the given SDDPBlock
 /** Writes the cuts contained in this SDDPSolverState into the
  * PolyhedralFunction of every sub-Block of every stage of the given
  * SDDPBlock, replacing the current ones. */

 void write( SDDPBlock * sddp_block ) const;

/*--------------------------------------------------------------------------*/
 /// serialize an SDDPSolverState into a netCDF::NcGroup
 /** This method serializes this SDDPSolverState into the provided
  * netCDF::NcGroup, so that it can later be read back by deserialize().
  *
  * After this SDDPSolverState is serialized, \p group will have the
  * dimension "TimeHorizon", containing the time horizon, and, for each t in
  * {0, ..., TimeHorizon - 1}, the group "PolyhedralFunction_t" containing
  * the serialization of the PolyhedralFunction associated with stage t, in
  * the standard PolyhedralFunction netCDF format. This is the same format
  * produced by SDDPBlock::serialize_cuts(), so that the cuts have one
  * canonical representation no matter whether they travel in a cuts file or
  * within the State of a Solver. */

 void serialize( netCDF::NcGroup & group ) const override;

/*-------------------------------- FRIENDS ---------------------------------*/

 friend class SDDPSolver;  // make SDDPSolver friend

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 void print( std::ostream &output ) const override {
  output << "SDDPSolverState [" << this << "] with";
  if( v_b.empty() )
   output << " no cuts.";
  else {
   output << std::endl;
   for( Index t = 0 ; t < v_b.size() ; ++t )
    output << v_b[ t ].size() << " cuts for stage " << t << std::endl;
   }
  }

/*--------------------------- PROTECTED FIELDS -----------------------------*/

 std::vector< bool > v_is_convex;
 ///< true if the PolyhedralFunction is a convex one

 std::vector< Index > v_num_var;
 ///< the number of variables of each PolyhedralFunction

 std::vector< PolyhedralFunction::MultiVector > v_A;
 ///< the A matrix of each PolyhedralFunction

 std::vector< PolyhedralFunction::RealVector > v_b;
 ///< the b vector of each PolyhedralFunction

 std::vector< PolyhedralFunction::FunctionValue > v_bound;
 ///< the global (lower or upper) bound of each PolyhedralFunction

/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/

private:

/*---------------------------- PRIVATE FIELDS ------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( SDDPSolverState ) )

/** @} end( group( SDDPSolver_CLASSES ) ) ----------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* SDDPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------------ End File SDDPSolver.h ---------------------------*/
/*--------------------------------------------------------------------------*/
