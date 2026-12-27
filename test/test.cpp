/*--------------------------------------------------------------------------*/
/*---------------------------- File test.cpp -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of SDDPSolver::get_ComputeConfig(), for SDDPSolver and for
 * ParallelSDDPSolver, which inherits it: the ComputeConfig of
 * SDDPCfg-slots.txt, with an int parameter and the four elements of the
 * extra Configuration (BlockConfig, BlockSolverConfig, the Configuration of
 * get_var_solution() and that of get_dual_solution()), is given to the
 * Solver and asked back, both "all" and "diff", and the parameter and the
 * four elements have to be there; a second Solver given what the first one
 * gave back has to give back the same, and after a reset with nullptr there
 * is no extra Configuration any more. No SDDPBlock is needed, as
 * set_ComputeConfig() only keeps the Configurations, which set_Block()
 * applies.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "BlockSolverConfig.h"
#include "ParallelSDDPSolver.h"
#include "SDDPSolver.h"

#include <iostream>
#include <memory>
#include <string>
#include <vector>

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

static int failures = 0;

static void check( bool condition , const std::string & what )
{
 if( ! condition ) {
  std::cerr << "FAILED: " << what << std::endl;
  ++failures;
  }
 }

/*--------------------------------------------------------------------------*/
// the value of a SimpleConfiguration< int >, -1 if it is not one

static int int_value( const Configuration * c )
{
 auto ic = dynamic_cast< const SimpleConfiguration< int > * >( c );
 return( ic ? ic->f_value : -1 );
 }

/*--------------------------------------------------------------------------*/
// whether cc carries what SDDPCfg-slots.txt sets

static void check_slots( const ComputeConfig * cc , const std::string & who )
{
 check( cc != nullptr , who + ": a ComputeConfig is given back" );
 if( ! cc )
  return;

 bool maxiter = false;
 for( const auto & p : cc->int_pars )
  if( p.first == "intMaxIter" )
   maxiter = ( p.second == 7 );
 check( maxiter , who + ": intMaxIter is 7" );

 auto extra = dynamic_cast<
  const SimpleConfiguration< std::vector< Configuration * > > * >(
                                                 cc->f_extra_Configuration );
 check( extra != nullptr , who + ": the extra Configuration is a vector" );
 if( ! extra )
  return;

 check( extra->f_value.size() == 4 , who + ": it has 4 elements" );
 if( extra->f_value.size() != 4 )
  return;

 auto bc = dynamic_cast< const BlockConfig * >( extra->f_value[ 0 ] );
 check( bc && ( int_value( bc->f_static_constraints_Configuration ) == 11 ) ,
        who + ": element 0 is the BlockConfig" );

 auto bsc = dynamic_cast< const BlockSolverConfig * >( extra->f_value[ 1 ] );
 check( bsc && ( bsc->get_SolverNames() ==
                 std::vector< std::string >{ "SDDPGreedySolver" } ) ,
        who + ": element 1 is the BlockSolverConfig" );

 check( int_value( extra->f_value[ 2 ] ) == 3 ,
        who + ": element 2 is the Configuration of get_var_solution()" );

 check( int_value( extra->f_value[ 3 ] ) == 5 ,
        who + ": element 3 is the Configuration of get_dual_solution()" );
 }

/*--------------------------------------------------------------------------*/

static void test_solver( const std::string & name ,
                         const ComputeConfig * scfg )
{
 std::unique_ptr< Solver > solver( Solver::new_Solver( name ) );
 check( dynamic_cast< SDDPSolver * >( solver.get() ) != nullptr ,
        name + " is an SDDPSolver" );
 if( ! solver )
  return;

 solver->set_ComputeConfig( scfg );

 std::unique_ptr< ComputeConfig > diff( solver->get_ComputeConfig( false ) );
 check_slots( diff.get() , name + " (diff)" );

 std::unique_ptr< ComputeConfig > all( solver->get_ComputeConfig( true ) );
 check_slots( all.get() , name + " (all)" );

 // what is given back configures another Solver as the first one
 std::unique_ptr< Solver > copy( Solver::new_Solver( name ) );
 copy->set_ComputeConfig( all.get() );
 std::unique_ptr< ComputeConfig > again( copy->get_ComputeConfig( true ) );
 check_slots( again.get() , name + " (copy)" );

 // a reset leaves no extra Configuration
 solver->set_ComputeConfig( nullptr );
 std::unique_ptr< ComputeConfig > reset( solver->get_ComputeConfig( true ) );
 check( ( ! reset ) || ( ! reset->f_extra_Configuration ) ,
        name + ": no extra Configuration after a reset" );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 std::unique_ptr< ComputeConfig > scfg( dynamic_cast< ComputeConfig * >(
                        Configuration::deserialize( "SDDPCfg-slots.txt" ) ) );
 if( ! scfg ) {
  std::cerr << "SDDPCfg-slots.txt is not a ComputeConfig" << std::endl;
  return( 1 );
  }

 test_solver( "SDDPSolver" , scfg.get() );
 test_solver( "ParallelSDDPSolver" , scfg.get() );

 if( failures ) {
  std::cerr << failures << " check(s) failed" << std::endl;
  return( 1 );
  }

 std::cout << "SDDPSolver::get_ComputeConfig: all checks passed" << std::endl;
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File test.cpp -------------------------------*/
/*--------------------------------------------------------------------------*/
