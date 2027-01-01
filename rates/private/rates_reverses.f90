! ***********************************************************************
!
!   Copyright (C) 2010  The MESA Team
!
!   This program is free software: you can redistribute it and/or modify
!   it under the terms of the GNU Lesser General Public License
!   as published by the Free Software Foundation,
!   either version 3 of the License, or (at your option) any later version.
!
!   This program is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!   See the GNU Lesser General Public License for more details.
!
!   You should have received a copy of the GNU Lesser General Public License
!   along with this program. If not, see <https://www.gnu.org/licenses/>.
!
! ***********************************************************************

      module rates_reverses

      implicit none


      contains

      ! pairs for the predefined reactions that are single reactions in reaclib.
      ! a rate given by the user as a table also sets the rate of the reverse, by detailed balance.
      subroutine set_reaction_reverses
         use rates_def

         reverse_reaction_id(ir_al27_pa_mg24) = ir_mg24_ap_al27
         reverse_reaction_id(ir_mg24_ap_al27) = ir_al27_pa_mg24

         reverse_reaction_id(ir_ar36_ag_ca40) = ir_ca40_ga_ar36
         reverse_reaction_id(ir_ca40_ga_ar36) = ir_ar36_ag_ca40

         reverse_reaction_id(ir_ar36_ga_s32) = ir_s32_ag_ar36
         reverse_reaction_id(ir_s32_ag_ar36) = ir_ar36_ga_s32

         reverse_reaction_id(ir_b8_gp_be7) = ir_be7_pg_b8
         reverse_reaction_id(ir_be7_pg_b8) = ir_b8_gp_be7

         reverse_reaction_id(ir_c12_ag_o16) = ir_o16_ga_c12
         reverse_reaction_id(ir_o16_ga_c12) = ir_c12_ag_o16

         reverse_reaction_id(ir_c12_ap_n15) = ir_n15_pa_c12
         reverse_reaction_id(ir_n15_pa_c12) = ir_c12_ap_n15

         reverse_reaction_id(ir_c12_pg_n13) = ir_n13_gp_c12
         reverse_reaction_id(ir_n13_gp_c12) = ir_c12_pg_n13

         reverse_reaction_id(ir_c12_to_he4_he4_he4) = ir_he4_he4_he4_to_c12
         reverse_reaction_id(ir_he4_he4_he4_to_c12) = ir_c12_to_he4_he4_he4

         reverse_reaction_id(ir_c13_pg_n14) = ir_n14_gp_c13
         reverse_reaction_id(ir_n14_gp_c13) = ir_c13_pg_n14

         reverse_reaction_id(ir_ca40_ag_ti44) = ir_ti44_ga_ca40
         reverse_reaction_id(ir_ti44_ga_ca40) = ir_ca40_ag_ti44

         reverse_reaction_id(ir_cr48_ag_fe52) = ir_fe52_ga_cr48
         reverse_reaction_id(ir_fe52_ga_cr48) = ir_cr48_ag_fe52

         reverse_reaction_id(ir_cr48_ga_ti44) = ir_ti44_ag_cr48
         reverse_reaction_id(ir_ti44_ag_cr48) = ir_cr48_ga_ti44

         reverse_reaction_id(ir_f17_gp_o16) = ir_o16_pg_f17
         reverse_reaction_id(ir_o16_pg_f17) = ir_f17_gp_o16

         reverse_reaction_id(ir_f17_pa_o14) = ir_o14_ap_f17
         reverse_reaction_id(ir_o14_ap_f17) = ir_f17_pa_o14

         reverse_reaction_id(ir_f18_gp_o17) = ir_o17_pg_f18
         reverse_reaction_id(ir_o17_pg_f18) = ir_f18_gp_o17

         reverse_reaction_id(ir_f17_pg_ne18) = ir_ne18_gp_f17
         reverse_reaction_id(ir_ne18_gp_f17) = ir_f17_pg_ne18

         reverse_reaction_id(ir_f18_pg_ne19) = ir_ne19_gp_f18
         reverse_reaction_id(ir_ne19_gp_f18) = ir_f18_pg_ne19

         reverse_reaction_id(ir_f18_pa_o15) = ir_o15_ap_f18
         reverse_reaction_id(ir_o15_ap_f18) = ir_f18_pa_o15

         reverse_reaction_id(ir_f19_gp_o18) = ir_o18_pg_f19
         reverse_reaction_id(ir_o18_pg_f19) = ir_f19_gp_o18

         reverse_reaction_id(ir_f19_pa_o16) = ir_o16_ap_f19
         reverse_reaction_id(ir_o16_ap_f19) = ir_f19_pa_o16

         reverse_reaction_id(ir_f19_pg_ne20) = ir_ne20_gp_f19
         reverse_reaction_id(ir_ne20_gp_f19) = ir_f19_pg_ne20

         reverse_reaction_id(ir_fe52_ag_ni56) = ir_ni56_ga_fe52
         reverse_reaction_id(ir_ni56_ga_fe52) = ir_fe52_ag_ni56

         reverse_reaction_id(ir_mg24_ag_si28) = ir_si28_ga_mg24
         reverse_reaction_id(ir_si28_ga_mg24) = ir_mg24_ag_si28

         reverse_reaction_id(ir_mg24_ga_ne20) = ir_ne20_ag_mg24
         reverse_reaction_id(ir_ne20_ag_mg24) = ir_mg24_ga_ne20

         reverse_reaction_id(ir_n13_pg_o14) = ir_o14_gp_n13
         reverse_reaction_id(ir_o14_gp_n13) = ir_n13_pg_o14

         reverse_reaction_id(ir_n14_ap_o17) = ir_o17_pa_n14
         reverse_reaction_id(ir_o17_pa_n14) = ir_n14_ap_o17

         reverse_reaction_id(ir_n14_pg_o15) = ir_o15_gp_n14
         reverse_reaction_id(ir_o15_gp_n14) = ir_n14_pg_o15

         reverse_reaction_id(ir_n15_ap_o18) = ir_o18_pa_n15
         reverse_reaction_id(ir_o18_pa_n15) = ir_n15_ap_o18

         reverse_reaction_id(ir_n15_pg_o16) = ir_o16_gp_n15
         reverse_reaction_id(ir_o16_gp_n15) = ir_n15_pg_o16

         reverse_reaction_id(ir_na23_pa_ne20) = ir_ne20_ap_na23
         reverse_reaction_id(ir_ne20_ap_na23) = ir_na23_pa_ne20

         reverse_reaction_id(ir_ne19_ga_o15) = ir_o15_ag_ne19
         reverse_reaction_id(ir_o15_ag_ne19) = ir_ne19_ga_o15

         reverse_reaction_id(ir_ne20_ga_o16) = ir_o16_ag_ne20
         reverse_reaction_id(ir_o16_ag_ne20) = ir_ne20_ga_o16

         reverse_reaction_id(ir_s32_ga_si28) = ir_si28_ag_s32
         reverse_reaction_id(ir_si28_ag_s32) = ir_s32_ga_si28

         reverse_reaction_id(ir_li7_pa_he4) = ir_he4_ap_li7
         reverse_reaction_id(ir_he4_ap_li7) = ir_li7_pa_he4

      end subroutine set_reaction_reverses


      end module rates_reverses


