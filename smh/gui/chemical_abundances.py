#!/usr/bin/env python
# -*- coding: utf-8 -*-

""" The chemical abundances tab in Spectroscopy Made Hard """

from __future__ import (division, print_function, absolute_import,
                        unicode_literals)

__all__ = ["ChemicalAbundancesTab"]

import logging
import matplotlib.gridspec
import numpy as np
import os
import sys
from PySide6 import QtCore, QtGui, QtWidgets
import time
from copy import deepcopy

import smh
from smh.gui.base import SMHSpecDisplay
from smh.gui.base import MeasurementTableModelBase, MeasurementTableModelProxy, MeasurementTableView
from smh.gui import base
from smh import utils
import mpl, style_utils
from matplotlib.ticker import MaxNLocator
from smh.photospheres.abundances import asplund_2009 as solar_composition
from smh.specutils import Spectrum1D
from smh.spectral_models import (ProfileFittingModel, SpectralSynthesisModel)

from spectral_models_table import SpectralModelsTableViewBase, SpectralModelsFilterProxyModel, SpectralModelsTableModelBase
from linelist_manager import TransitionsDialog

logger = logging.getLogger(__name__)


# Holmbeck added this
# WARNING - this removes the messages from MOOG
# ===================================================
# Get the SMHR root logger (if exists) or root
smh_logger = logging.getLogger("smh")
root_logger = logging.getLogger()

# 1. Make sure your module and its parents are allowed to emit DEBUG messages
logger.setLevel(logging.INFO)
smh_logger.setLevel(logging.INFO)
root_logger.setLevel(logging.INFO)

# 2. Prevent duplicate output by NOT adding a new handler if one already exists
if not logger.handlers:
    # Use the same formatting style as other SMHR logs
    handler = logging.StreamHandler()
    formatter = logging.Formatter(
        "%(asctime)s [%(levelname)-8s] %(message)s",
        "%Y-%m-%d %H:%M:%S"
    )
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.propagate = False  # ensure we don't send messages up to root again
# ===================================================


if sys.platform == "darwin":
        
    # See http://successfulsoftware.net/2013/10/23/fixing-qt-4-for-mac-os-x-10-9-mavericks/
    substitutes = [
        (".Lucida Grande UI", "Lucida Grande"),
        (".Helvetica Neue DeskInterface", "Helvetica Neue")
    ]
    for substitute in substitutes:
        QtGui.QFont.insertSubstitution(*substitute)

_QFONT = QtGui.QFont("Helvetica Neue", 12)
_ROWHEIGHT = 30
DOUBLE_CLICK_INTERVAL = 0.1 # MAGIC HACK
PICKER_TOLERANCE = 10 # MAGIC HACK


class ChemicalAbundancesTab(QtWidgets.QWidget):
    def __init__(self, parent):
        super(ChemicalAbundancesTab, self).__init__(parent)

        self.parent = parent
        self.FeH = np.nan

        #############################################################
        #### Create Layout of main widgets
        #############################################################

        self.parent_layout = QtWidgets.QVBoxLayout(self)
        ################
        # TOP: Spectrum
        ################
        self.figure = SMHSpecDisplay(None, self.parent.session, enable_masks=True,
                                     get_selected_model=self._get_selected_model)
        self.ax_spectrum = self.figure.ax_spectrum
        self.ax_residual = self.figure.ax_residual
        self.parent_layout.addWidget(self.figure)
        self.figure.add_callback_after_fit(self.refresh_current_model)
        self.figure.add_callback_after_fit(self.summarize_current_table)
        self.figure.mpl_connect("key_press_event", self.key_press_selectcheck)
        self.figure.mpl_connect("key_press_event", self.key_press_automask_sigma)
        ## Stuff for extra synthesis
        self.extra_spec_1 = self.ax_spectrum.plot([np.nan],[np.nan], ls='-', color="#ffbc37", lw=1.5, zorder=9998)[0]
        self.extra_spec_2 = self.ax_spectrum.plot([np.nan],[np.nan], ls='-', color="#bb22e5", lw=1.5, zorder=9998)[0]
        #self.extra_spec_none = self.ax_spectrum.plot([np.nan],[np.nan], ls='-', color='teal', lw=1.2, zorder=9999)[0]
        
        ################
        # BOTTOM
        ################
        bot_layout = QtWidgets.QHBoxLayout()
        # Measurement List (LHS)
        bot_lhs_layout = self._create_measurement_list()
        bot_layout.addLayout(bot_lhs_layout, 3)
        # Model fitting options (RHS)
        self._create_fitting_options_widget()
        bot_layout.addWidget(self.opt_tabs, 2)
        
        self.parent_layout.addLayout(bot_layout)

        #############################################################
        #### Connect signals
        #############################################################
        # Not: signals for spectrum plot already connected

        # Connect filter combo box
        self.filter_combo_box.currentIndexChanged.connect(self.filter_combo_box_changed)
        
        # Update selected-line markers without re-synthesizing delta spectra.
        _ = self.synth_abund_table.selectionModel()
        _.selectionChanged.connect(
            lambda *_: self.update_spectrum_figure(clear_extra=False))

        # Connect buttons
        self.btn_fit_all.clicked.connect(self.fit_all_profiles)
        self.btn_measure_all.clicked.connect(self.measure_all)

        # TODO 

        # Set up things as if a fresh session
        self._currently_plotted_element = "All"
        self.new_session_loaded()
        
        # E. Holmbeck: don't mind me...
        self.acceptables_only = True

    def init_tab(self):
        """
        Call this to update the state of the tab from the session.
        """
        

    def new_session_loaded(self):
        """
        Call this whenever you have a new session or a new normalized spectrum
        """
        session = self.parent.session
        if session is None: return None
        #logger.debug("LOADING NEW SESSION")
        self.figure.new_session(session)
        self.refresh_table()
        self.summarize_current_table()
        self.refresh_plots()
        self.update_fitting_options()
        return None

    def _create_measurement_list(self):
        bot_lhs_layout = QtWidgets.QVBoxLayout()
        bot_lhs_layout.setSpacing(6)
        hbox = QtWidgets.QHBoxLayout()
        self.filter_combo_box = QtWidgets.QComboBox(self)
        self.filter_combo_box.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToContents)
        self.filter_combo_box.addItem("All")
        self.element_summary_text = QtWidgets.QLabel(self)
        self.element_summary_text.setText("Please load spectral models (or fit all)")
        sp = QtWidgets.QSizePolicy(QtWidgets.QSizePolicy.Minimum, 
                               QtWidgets.QSizePolicy.Minimum)
        self.element_summary_text.setSizePolicy(sp)
        hbox.addWidget(self.filter_combo_box)
        hbox.addWidget(self.element_summary_text)
        bot_lhs_layout.addLayout(hbox)

        self.full_measurement_model = MeasurementTableModelBase(
            self, self.parent.session, [
                "is_acceptable",
                "species",
                "wavelength",
                "abundances",
                "equivalent_width",
                "reduced_equivalent_width",
                "fwhm",
                "equivalent_width_uncertainty",
                "expot","loggf",
                "is_upper_limit",
                "user_flag"
            ])
        self.measurement_model = MeasurementTableModelProxy(self)
        self.measurement_model.setSourceModel(self.full_measurement_model)
        vbox, measurement_view, btn_filter, btn_refresh = base.create_measurement_table_with_buttons(
            self, self.measurement_model, self.parent.session, 
            callbacks_after_menu=[self.refresh_current_model,
                                  self.summarize_current_table,
                                  self.refresh_plots],
            display_fitting_options=True)
        self.measurement_view = measurement_view
        self.measurement_model.add_view_to_update(self.measurement_view)
        self.measurement_model.add_callback_after_setData(self.summarize_current_table)
        self.measurement_model.add_callback_after_setData(self.update_fitting_options)
        _ = self.measurement_view.selectionModel()
        _.selectionChanged.connect(self.selected_model_changed)
        self.measurement_view.setSizePolicy(QtWidgets.QSizePolicy(
            QtWidgets.QSizePolicy.Minimum, QtWidgets.QSizePolicy.MinimumExpanding))
        self.btn_filter_acceptable = btn_filter
        self.btn_filter_acceptable.clicked.connect(self.refresh_plots)
        self.btn_refresh = btn_refresh
        self.btn_refresh.clicked.connect(self.new_session_loaded)
        bot_lhs_layout.addLayout(vbox)

        # Buttons
        hbox = QtWidgets.QHBoxLayout()
        sp = QtWidgets.QSizePolicy(
            QtWidgets.QSizePolicy.Minimum, 
            QtWidgets.QSizePolicy.Minimum
        )
        self.btn_fit_all = QtWidgets.QPushButton(self)
        self.btn_fit_all.setText("Fit all acceptable EW")
        self.btn_fit_all.setToolTip("Fit all acceptable equivalent-width measurements.")
        self.btn_fit_all.setSizePolicy(sp)
        self.btn_measure_all = QtWidgets.QPushButton(self)
        self.btn_measure_all.setText("Abundances from EW")
        self.btn_measure_all.setToolTip(
            "Calculate abundances and update the abundance table from the measured equivalent widths."
        )
        self.btn_measure_all.setSizePolicy(sp)
        hbox.addWidget(self.btn_fit_all)
        hbox.addWidget(self.btn_measure_all)
        bot_lhs_layout.addLayout(hbox)
        
        return bot_lhs_layout

    def _create_fitting_options_widget(self):
        self.opt_tabs = QtWidgets.QTabWidget(self)
        sp = QtWidgets.QSizePolicy(
            QtWidgets.QSizePolicy.Minimum,
            QtWidgets.QSizePolicy.MinimumExpanding)
        self.opt_tabs.setSizePolicy(sp)

        def _create_line_in_hbox(parent, text, bot, top, dec, validate_int=False):
            hbox = QtWidgets.QHBoxLayout()
            hbox.setSpacing(0)
            hbox.setContentsMargins(0,0,0,0)
            label = QtWidgets.QLabel(parent)
            label.setText(text)
            label.setFont(_QFONT)
            line = QtWidgets.QLineEdit(parent)
            line.setMinimumSize(QtCore.QSize(60, 0))
            line.setMaximumSize(QtCore.QSize(60, _ROWHEIGHT))
            line.setFont(_QFONT)
            if validate_int:
                line.setValidator(QtGui.QIntValidator(bot, top, line))
            else:
                line.setValidator(QtGui.QDoubleValidator(bot, top, dec, line))
            hbox.addWidget(label)
            hbox.addItem(QtWidgets.QSpacerItem(40, _ROWHEIGHT, QtWidgets.QSizePolicy.Expanding,
                                           QtWidgets.QSizePolicy.Minimum))
            hbox.addWidget(line)
            return hbox, label, line

        def _create_checkline_in_hbox(parent, text, bot, top, dec):
            hbox = QtWidgets.QHBoxLayout()
            hbox.setSpacing(0)
            hbox.setContentsMargins(0,0,0,0)
            checkbox = QtWidgets.QCheckBox(parent)
            label = QtWidgets.QLabel(parent)
            label.setText(text)
            label.setFont(_QFONT)
            line = QtWidgets.QLineEdit(parent)
            line.setMinimumSize(QtCore.QSize(60, 0))
            line.setMaximumSize(QtCore.QSize(60, _ROWHEIGHT))
            line.setFont(_QFONT)
            line.setValidator(QtGui.QDoubleValidator(bot, top, dec, line))
            hbox.addWidget(checkbox)
            hbox.addItem(QtWidgets.QSpacerItem(10, 10, QtWidgets.QSizePolicy.Fixed,
                                           QtWidgets.QSizePolicy.Minimum))
            hbox.addWidget(label)
            hbox.addItem(QtWidgets.QSpacerItem(20, _ROWHEIGHT, QtWidgets.QSizePolicy.Expanding,
                                           QtWidgets.QSizePolicy.Minimum))
            hbox.addWidget(line)
            return hbox, checkbox, label, line

        def _create_combo_in_hbox(parent, text):
            hbox = QtWidgets.QHBoxLayout()
            hbox.setSpacing(0)
            hbox.setContentsMargins(0,0,0,0)
            label = QtWidgets.QLabel(parent)
            label.setText(text)
            label.setFont(_QFONT)
            combo = QtWidgets.QComboBox(parent)
            combo.setFont(_QFONT)
            combo.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToContents)
            combo.setMinimumSize(QtCore.QSize(60, 0))
            combo.setMaximumSize(QtCore.QSize(1000, _ROWHEIGHT))
            hbox.addWidget(label)
            hbox.addItem(QtWidgets.QSpacerItem(20, _ROWHEIGHT, QtWidgets.QSizePolicy.Expanding,
                                           QtWidgets.QSizePolicy.Minimum))
            hbox.addWidget(combo)
            return hbox, label, combo

        def _create_checkcombo_in_hbox(parent, text):
            hbox = QtWidgets.QHBoxLayout()
            hbox.setSpacing(0)
            hbox.setContentsMargins(0,0,0,0)
            checkbox = QtWidgets.QCheckBox(parent)
            label = QtWidgets.QLabel(parent)
            label.setText(text)
            label.setFont(_QFONT)
            combo = QtWidgets.QComboBox(parent)
            combo.setFont(_QFONT)
            combo.setMinimumSize(QtCore.QSize(60, 0))
            combo.setMaximumSize(QtCore.QSize(60, _ROWHEIGHT))
            hbox.addWidget(checkbox)
            hbox.addItem(QtWidgets.QSpacerItem(10, 10, QtWidgets.QSizePolicy.Fixed,
                                           QtWidgets.QSizePolicy.Minimum))
            hbox.addWidget(label)
            hbox.addItem(QtWidgets.QSpacerItem(20, _ROWHEIGHT, QtWidgets.QSizePolicy.Expanding,
                                           QtWidgets.QSizePolicy.Minimum))
            hbox.addWidget(combo)
            return hbox, checkbox, label, combo

        ###################
        ### Profile options
        self.tab_profile = QtWidgets.QWidget(self.opt_tabs)

        Left = QtCore.Qt.AlignmentFlag.AlignLeft | QtCore.Qt.AlignmentFlag.AlignVCenter
        Right = QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter

        # 7 rows x 4 columns: [label | value] [label | value]
        grid = QtWidgets.QGridLayout()
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(2)
        for col in range(4):
            grid.setColumnStretch(col, 1)

        outer = QtWidgets.QVBoxLayout(self.tab_profile)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(6)
        outer.addLayout(grid, 5)
        outer.addStretch(1)     # keeps the grid at the top of the tab

        def checkbox_with_label(checkbox, label):
            """A checkbox and its label packed together into one grid cell."""
            cell = QtWidgets.QHBoxLayout()
            cell.setContentsMargins(0, 0, 0, 0)
            cell.setSpacing(12)
            cell.addWidget(checkbox)
            cell.addWidget(label)
            return cell

        ### Left half (columns 0-1)
        hbox, label, line = _create_line_in_hbox(
            self.tab_profile, "View Window Range: ( \u00B1 )", 0, 1000, 1
        )
        self.edit_view_window = line
        grid.addWidget(label, 0, 0, alignment=Left)
        grid.addWidget(line, 0, 1, alignment=Right)

        hbox, label, line = _create_line_in_hbox(
            self.tab_profile, "Fit Window Range: ( \u00B1 )", -4, 1000, 1
        )
        self.edit_fit_window = line
        grid.addWidget(label, 1, 0, alignment=Left)
        grid.addWidget(line, 1, 1, alignment=Right)

        hbox, checkbox, label, combo = _create_checkcombo_in_hbox(
            self.tab_profile, "nth-degree Poly. (cont.)"
        )
        self.checkbox_continuum = checkbox
        self.combo_continuum = combo
        for i in range(10):
            self.combo_continuum.addItem(f"{i:.0f}")
        grid.addLayout(checkbox_with_label(checkbox, label), 2, 0, alignment=Left)
        grid.addWidget(combo, 2, 1, alignment=Right)

        hbox, checkbox, label, line = _create_checkline_in_hbox(
            self.tab_profile, "RV tol.", 0, 100, 2
        )
        self.checkbox_vrad_tolerance = checkbox
        self.edit_vrad_tolerance = line
        grid.addLayout(checkbox_with_label(checkbox, label), 3, 0, alignment=Left)
        grid.addWidget(line, 3, 1, alignment=Right)

        hbox, checkbox, label, line = _create_checkline_in_hbox(
            self.tab_profile, "Wavelength tol.", 0, 10, 2
        )
        self.checkbox_wavelength_tolerance = checkbox
        self.edit_wavelength_tolerance = line
        grid.addLayout(checkbox_with_label(checkbox, label), 4, 0, alignment=Left)
        grid.addWidget(line, 4, 1, alignment=Right)

        ### Right half (columns 2-3)
        hbox, label, combo = _create_combo_in_hbox(
            self.tab_profile, "Profile Type:")
        self.combo_profile = combo
        for each in ("Gaussian", "Lorentzian", "Voigt"):
            self.combo_profile.addItem(each)
        grid.addWidget(label, 0, 2, alignment=Left)
        grid.addWidget(combo, 0, 3, alignment=Right)

        hbox, label, line = _create_line_in_hbox(
            self.tab_profile, "Automask sigma", 0, 100, 2
        )
        self.edit_detection_sigma = line
        grid.addWidget(label, 1, 2, alignment=Left)
        grid.addWidget(line, 1, 3, alignment=Right)

        hbox, label, line = _create_line_in_hbox(
            self.tab_profile, "Automask pixels", 0, 100, np.nan, validate_int=True
        )
        self.edit_detection_pixels = line
        grid.addWidget(label, 2, 2, alignment=Left)
        grid.addWidget(line, 2, 3, alignment=Right)

        # The checkboxes span both right-hand columns, left-aligned.
        self.checkbox_use_central_weighting = QtWidgets.QCheckBox(self.tab_profile)
        self.checkbox_use_central_weighting.setText("Central Pixel Weighting")
        self.checkbox_use_central_weighting.setFont(_QFONT)
        grid.addWidget(self.checkbox_use_central_weighting, 3, 2, 1, 2, alignment=Left)

        self.checkbox_use_antimasks = QtWidgets.QCheckBox(self.tab_profile)
        self.checkbox_use_antimasks.setText("Use Antimasks")
        self.checkbox_use_antimasks.setEnabled(False) # Editable by shift clicking only
        self.checkbox_use_antimasks.setFont(_QFONT)
        grid.addWidget(self.checkbox_use_antimasks, 4, 2, 1, 2, alignment=Left)

        self.checkbox_upper_limit = QtWidgets.QCheckBox(self.tab_profile)
        self.checkbox_upper_limit.setText("Upper Limit?")
        self.checkbox_upper_limit.setFont(_QFONT)
        grid.addWidget(self.checkbox_upper_limit, 5, 2, 1, 2, alignment=Left)

        ### Bottom row: each button spans two columns
        self.btn_clear_masks = QtWidgets.QPushButton(self.tab_profile)
        self.btn_clear_masks.setText("Clear Masks")
        self.btn_clear_masks.setToolTip("Clear the masks applied to the selected profile and re-fit the model.")
        grid.addWidget(self.btn_clear_masks, 6, 0, 1, 2)

        self.btn_fit_one = QtWidgets.QPushButton(self.tab_profile)
        self.btn_fit_one.setText("Fit Model")
        self.btn_fit_one.setToolTip("Fit the model to the selected profile.")
        grid.addWidget(self.btn_fit_one, 6, 2, 1, 2)

        ### Finish Profile Tab
        self.opt_tabs.addTab(self.tab_profile, "Profile")
        
        # Connect Signals for Profile: after synthesis

        ###################
        ### Synthesis options
        self.tab_synthesis = QtWidgets.QWidget(self.opt_tabs)
        tab_hbox = QtWidgets.QHBoxLayout(self.tab_synthesis)
        tab_hbox.setSpacing(0)
        tab_hbox.setContentsMargins(0,0,0,0)

        ### LHS
        vbox_lhs = QtWidgets.QVBoxLayout()
        vbox_lhs.setSpacing(0)
        vbox_lhs.setContentsMargins(0,0,0,0)

        hbox, label, line = _create_line_in_hbox(
            self.tab_synthesis, "View Window Range: ( \u00B1 )", -1000, 1000, 1
        )
        self.edit_view_window_2 = line
        self.edit_view_window_2.setToolTip(
            "The window range of the spectrum to display around the selected line."
        )
        vbox_lhs.addLayout(hbox)

        hbox, label, line = _create_line_in_hbox(
            self.tab_synthesis, "Fit Window Range: ( \u00B1 )", -4, 1000, 1
        )
        self.edit_fit_window_2 = line
        self.edit_fit_window_2.setToolTip(
            "The window range of the spectrum to fit around the selected line."
        )
        vbox_lhs.addLayout(hbox)

        hbox, checkbox, label, combo = _create_checkcombo_in_hbox(
            self.tab_synthesis, "nth-degree Poly. (cont.)"
        )
        self.checkbox_continuum_2 = checkbox
        self.combo_continuum_2 = combo
        for i in range(10):
            self.combo_continuum_2.addItem(f"{i:.0f}")
        vbox_lhs.addLayout(hbox)
        self.combo_continuum_2.setToolTip(
            "The degree of the polynomial to use for the continuum."
        )

        hbox, label, line = _create_line_in_hbox(
            self.tab_synthesis, "Manual cont.", -10, 10, 4)
        self.edit_manual_continuum = line
        self.edit_manual_continuum.setToolTip(
            "Manually set the vertical continuum level for the synthesis fit."
        )
        vbox_lhs.addLayout(hbox)

        hbox, checkbox, label, line = _create_checkline_in_hbox(
            self.tab_synthesis, "RV tol.", 0, 100, 2
        )
        self.checkbox_vrad_tolerance_2 = checkbox
        self.edit_vrad_tolerance_2 = line
        self.edit_vrad_tolerance_2.setToolTip(
            "The tolerance for the radial velocity in the synthesis fit."
        )
        vbox_lhs.addLayout(hbox)
        
        hbox, label, line = _create_line_in_hbox(
            self.tab_synthesis, "Manual RV",  -1000, 1000, 4
        )
        self.edit_manual_rv = line
        self.edit_manual_rv.setToolTip(
            "Manually set the radial velocity for the synthesis fit."
        )
        vbox_lhs.addLayout(hbox)

        hbox, checkbox, label, line = _create_checkline_in_hbox(
            self.tab_synthesis, "Smoothing", 0, 10, 4
        )
        self.checkbox_model_smoothing = checkbox
        self.edit_manual_smoothing = line
        self.edit_manual_smoothing.setToolTip(
            "Manually set the smoothing for the synthesis fit."
        )
        vbox_lhs.addLayout(hbox)
        
        hbox, label, line = _create_line_in_hbox(
            self.tab_synthesis, "Initial abund bound", 0.01, 2, 2
        )
        self.edit_initial_abundance_bound = line
        self.edit_initial_abundance_bound.setToolTip(
            "The initial abundance search range for the synthesis fit."
        )
        vbox_lhs.addLayout(hbox)

        hbox, label, line = _create_line_in_hbox(
            self.tab_synthesis, "Max fit time (s)", 1, 86400, 0,
            validate_int=True
        )
        self.edit_max_fit_time = line
        self.edit_max_fit_time.setText("30")
        self.edit_max_fit_time.setToolTip(
            "Maximum time alloted for each synthesis fit; batch fitting resets the limit for each line."
        )
        vbox_lhs.addLayout(hbox)

        ### RHS
        vbox_rhs = QtWidgets.QVBoxLayout()
        vbox_rhs.setSpacing(0)
        vbox_rhs.setContentsMargins(0,0,0,0)

        # Element abundance table
        self.synth_abund_table = SynthesisAbundanceTableView(self.tab_synthesis, )
        self.synth_abund_table_model = SynthesisAbundanceTableModel(self)
        self.synth_abund_table.setModel(self.synth_abund_table_model)
        self.synth_abund_table.resizeColumnsToContents()
        self.synth_abund_table.verticalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
        self.synth_abund_table.verticalHeader().setDefaultSectionSize(_ROWHEIGHT)
        self.synth_abund_table.setColumnWidth(0, 30) # MAGIC
        self.synth_abund_table.setColumnWidth(1, 50) # MAGIC
        # self.synth_abund_table.horizontalHeader().setSectionResizeMode(
        #     QtWidgets.QHeaderView.Stretch
        # )
        self.synth_abund_table.horizontalHeader().setStretchLastSection(True)
        sp = QtWidgets.QSizePolicy(QtWidgets.QSizePolicy.MinimumExpanding, 
                                   QtWidgets.QSizePolicy.MinimumExpanding)
        self.synth_abund_table.setSizePolicy(sp)
        vbox_rhs.addWidget(self.synth_abund_table)



        # Button Row: 1
        self.btn_synthesize = QtWidgets.QPushButton(self.tab_synthesis)
        self.btn_synthesize.setText("Synthesize")
        self.btn_synthesize.setToolTip(
            "Synthesize the selected model with the current parameters and abundances."
        )
        vbox_rhs.addWidget(self.btn_synthesize)

        # Button Row: 2
        grid = QtWidgets.QGridLayout()
        grid.setHorizontalSpacing(8)
        grid.setVerticalSpacing(0)
        grid.setContentsMargins(0,0,0,0)

        self.checkbox_upper_limit_2 = QtWidgets.QCheckBox(self.tab_synthesis)
        self.checkbox_upper_limit_2.setText("Upper Limit?")
        self.checkbox_upper_limit_2.setFont(_QFONT)
        grid.addWidget(self.checkbox_upper_limit_2, 0, 0)

        self.btn_find_upper_limit = QtWidgets.QPushButton(self.tab_synthesis)
        self.btn_find_upper_limit.setText("Calc. Upper Limit:")
        self.btn_find_upper_limit.setToolTip(
            "Calculate an abundance upper limit for the selected profile."
        )
        self.btn_find_upper_limit.setFont(_QFONT)
        grid.addWidget(self.btn_find_upper_limit, 0, 2)
        vbox_rhs.addLayout(grid)

        line = QtWidgets.QLineEdit(self.tab_synthesis)
        line.setMinimumSize(QtCore.QSize(20, 0))
        line.setMaximumSize(QtCore.QSize(25, _ROWHEIGHT))
        line.setFont(_QFONT)
        line.setValidator(QtGui.QDoubleValidator(0, 10, 1, line))
        line.setText("3.0")
        self.edit_ul_sigma = line
        grid.addWidget(self.edit_ul_sigma, 0, 3)

        label = QtWidgets.QLabel(self.tab_synthesis)
        label.setText(u"\u03C3")
        label.setFont(_QFONT)
        label.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        grid.addWidget(label, 0, 4)

        # Button Row: 3
        hbox = QtWidgets.QHBoxLayout()
        self.btn_update_abund_table = QtWidgets.QPushButton(self.tab_synthesis)
        self.btn_update_abund_table.setText("Update Ab. Table")
        self.btn_update_abund_table.setToolTip(
            "Update the abundance table to account for other element contributions to the profile."
        )
        #vbox_rhs.addWidget(self.btn_update_abund_table)
        hbox.addWidget(self.btn_update_abund_table)

        self.btn_fit_synth = QtWidgets.QPushButton(self.tab_synthesis)
        self.btn_fit_synth.setText("Fit Model")
        self.btn_fit_synth.setToolTip("Fit the selected synthetic spectrum model.")
        #vbox_rhs.addWidget(self.btn_fit_synth)
        hbox.addWidget(self.btn_fit_synth)

        vbox_rhs.addLayout(hbox)

        # Button Row: 4
        hbox = QtWidgets.QHBoxLayout()
        self.btn_fit_all_synth = QtWidgets.QPushButton(self.tab_synthesis)
        self.btn_fit_all_synth.setText("Re-Synth. All")
        self.btn_fit_all_synth.setToolTip("Re-synthesize all synthetic spectrum models.")
        hbox.addWidget(self.btn_fit_all_synth)

        self.btn_fit_remaining_synth = QtWidgets.QPushButton(self.tab_synthesis)
        self.btn_fit_remaining_synth.setText("Synth. Remaining")
        self.btn_fit_remaining_synth.setToolTip(
            "Synthesize all remaining unacceptable synthetic-spectrum lines across all elements."
        )
        hbox.addWidget(self.btn_fit_remaining_synth)

        vbox_rhs.addLayout(hbox)

        # Button Row: 5
        hbox = QtWidgets.QHBoxLayout()
        self.btn_reset_synth = QtWidgets.QPushButton(self.tab_synthesis)
        self.btn_reset_synth.setText("Reset Synth.")
        self.btn_reset_synth.setToolTip("Clear the masks applied and reset the synthesis of the selected profile.")
        hbox.addWidget(self.btn_reset_synth)

        self.btn_export_synth = QtWidgets.QPushButton(self.tab_synthesis)
        self.btn_export_synth.setText("Export Synth.")
        self.btn_export_synth.setToolTip("Export the synthetic spectra fits and associated data for the selected profile.")
        hbox.addWidget(self.btn_export_synth)

        vbox_rhs.addLayout(hbox)

        ### Finish Synthesis Tab
        tab_hbox.addLayout(vbox_lhs, 3)
        tab_hbox.addLayout(vbox_rhs, 4)
        self.opt_tabs.addTab(self.tab_synthesis, "Synthesis")

        ## opt_tabs settings
        ## TODO: for some reason, the window automatically expands ruthlessly unless I put this in...
        #self.opt_tabs.setMaximumSize(400,250)
        #self.opt_tabs.tabBar().setFont(_QFONT)
        # There's actually no need to show the tabs!
        # self.opt_tabs.tabBar().setMaximumSize(0,0)

        # Connect signals for Profile and Synthesis
        self._connect_profile_signals()

    def _disconnect_profile_signals(self):
        ## TODO NEXT: in PySide2, there is a bug with disconnecting signals.
        ## Recommended to switch to PyQt5 for this, which introduces other issues...
        for signal_obj, method in self._profile_signals:
            signal_obj.disconnect(method)
        for signal_obj, method in self._synth_signals:
            signal_obj.disconnect(method)
    def _connect_profile_signals(self):
        self.edit_view_window.textChanged.connect(self.update_edit_view_window)
        self.edit_fit_window.textChanged.connect(self.update_edit_fit_window)
        self.edit_fit_window.returnPressed.connect(self.fit_one)
        self.checkbox_continuum.stateChanged.connect(self.clicked_checkbox_continuum)
        self.checkbox_continuum.stateChanged.connect(self.fit_one)
        self.combo_continuum.currentIndexChanged.connect(self.update_continuum_order)
        self.combo_continuum.currentIndexChanged.connect(self.fit_one)
        self.checkbox_vrad_tolerance.stateChanged.connect(self.clicked_checkbox_vrad_tolerance)
        self.checkbox_vrad_tolerance.stateChanged.connect(self.fit_one)
        self.edit_vrad_tolerance.textChanged.connect(self.update_vrad_tolerance)
        self.edit_vrad_tolerance.returnPressed.connect(self.fit_one)
        self.combo_profile.currentIndexChanged.connect(self.update_combo_profile)
        self.combo_profile.currentIndexChanged.connect(self.fit_one)
        self.edit_detection_sigma.textChanged.connect(self.update_detection_sigma)
        self.edit_detection_sigma.returnPressed.connect(self.fit_one)
        self.edit_detection_pixels.textChanged.connect(self.update_detection_pixels)
        self.edit_detection_pixels.returnPressed.connect(self.fit_one)
        self.checkbox_use_central_weighting.stateChanged.connect(self.clicked_checkbox_use_central_weighting)
        self.checkbox_use_central_weighting.stateChanged.connect(self.fit_one)
        self.checkbox_use_antimasks.stateChanged.connect(self.clicked_checkbox_use_antimasks)
        self.checkbox_wavelength_tolerance.stateChanged.connect(self.clicked_checkbox_wavelength_tolerance)
        self.checkbox_wavelength_tolerance.stateChanged.connect(self.fit_one)
        self.edit_wavelength_tolerance.textChanged.connect(self.update_wavelength_tolerance)
        self.edit_wavelength_tolerance.returnPressed.connect(self.fit_one)
        self.checkbox_upper_limit.stateChanged.connect(self.clicked_checkbox_upper_limit)
        self.btn_fit_one.clicked.connect(self.fit_one)
        self.btn_reset_synth.clicked.connect(self.clicked_btn_reset_synth)
        self.btn_clear_masks.clicked.connect(self.clicked_btn_clear_masks)
        self._profile_signals = [
            (self.edit_view_window.textChanged, self.update_edit_view_window),
            (self.edit_fit_window.textChanged, self.update_edit_fit_window),
            (self.edit_fit_window.returnPressed, self.fit_one),
            (self.checkbox_continuum.stateChanged, self.clicked_checkbox_continuum),
            (self.checkbox_continuum.stateChanged, self.fit_one),
            (self.combo_continuum.currentIndexChanged, self.update_continuum_order),
            (self.combo_continuum.currentIndexChanged, self.fit_one),
            (self.checkbox_vrad_tolerance.stateChanged, self.clicked_checkbox_vrad_tolerance),
            (self.checkbox_vrad_tolerance.stateChanged, self.fit_one),
            (self.edit_vrad_tolerance.textChanged, self.update_vrad_tolerance),
            (self.edit_vrad_tolerance.returnPressed, self.fit_one),
            (self.combo_profile.currentIndexChanged, self.update_combo_profile),
            (self.combo_profile.currentIndexChanged, self.fit_one),
            (self.edit_detection_sigma.textChanged, self.update_detection_sigma),
            (self.edit_detection_sigma.returnPressed, self.fit_one),
            (self.edit_detection_pixels.textChanged, self.update_detection_pixels),
            (self.edit_detection_pixels.returnPressed, self.fit_one),
            (self.checkbox_use_central_weighting.stateChanged, self.clicked_checkbox_use_central_weighting),
            (self.checkbox_use_central_weighting.stateChanged, self.fit_one),
            (self.checkbox_use_antimasks.stateChanged, self.clicked_checkbox_use_antimasks),
            (self.checkbox_wavelength_tolerance.stateChanged, self.clicked_checkbox_wavelength_tolerance),
            (self.checkbox_wavelength_tolerance.stateChanged, self.fit_one),
            (self.edit_wavelength_tolerance.textChanged, self.update_wavelength_tolerance),
            (self.edit_wavelength_tolerance.returnPressed, self.fit_one),
            (self.checkbox_upper_limit.stateChanged, self.clicked_checkbox_upper_limit),
            (self.btn_fit_one.clicked, self.fit_one),
            (self.btn_clear_masks.clicked, self.clicked_btn_clear_masks),
            (self.btn_reset_synth.clicked, self.clicked_btn_reset_synth)
        ]

        #self.synthDefaultAction = self.fit_one

        self.edit_view_window_2.textChanged.connect(self.update_edit_view_window_2)
        self.edit_fit_window_2.textChanged.connect(self.update_edit_fit_window_2)
        self.checkbox_continuum_2.stateChanged.connect(self.clicked_checkbox_continuum_2)
        #self.checkbox_continuum_2.stateChanged.connect(self.synthDefaultAction)
        self.combo_continuum_2.currentIndexChanged.connect(self.update_continuum_order_2)
        #self.combo_continuum_2.currentIndexChanged.connect(self.synthDefaultAction)
        self.edit_manual_continuum.textChanged.connect(self.update_edit_manual_continuum)
        #self.edit_manual_continuum.returnPressed.connect(self.synthDefaultAction)
        self.checkbox_vrad_tolerance_2.stateChanged.connect(self.clicked_checkbox_vrad_tolerance_2)
        #self.checkbox_vrad_tolerance_2.stateChanged.connect(self.synthDefaultAction)
        self.edit_vrad_tolerance_2.textChanged.connect(self.update_vrad_tolerance_2)
        #self.edit_vrad_tolerance_2.returnPressed.connect(self.synthDefaultAction)
        self.edit_manual_rv.textChanged.connect(self.update_manual_rv)
        #self.edit_manual_rv.returnPressed.connect(self.synthDefaultAction)
        self.checkbox_model_smoothing.stateChanged.connect(self.clicked_checkbox_model_smoothing)
        #self.checkbox_model_smoothing.stateChanged.connect(self.synthDefaultAction)
        self.edit_manual_smoothing.textChanged.connect(self.update_manual_smoothing)
        #self.edit_manual_smoothing.returnPressed.connect(self.synthDefaultAction)
        self.edit_initial_abundance_bound.textChanged.connect(self.update_initial_abundance_bound)
        #self.edit_initial_abundance_bound.returnPressed.connect(self.synthDefaultAction)
        self.btn_synthesize.clicked.connect(self.synthesize_current_model)
        self.checkbox_upper_limit_2.stateChanged.connect(self.clicked_checkbox_upper_limit_2)
        self.btn_find_upper_limit.clicked.connect(self.clicked_btn_find_upper_limit)
        self.btn_fit_synth.clicked.connect(self.fit_one)
        self.btn_update_abund_table.clicked.connect(self.clicked_btn_update_abund_table)
        self.btn_reset_synth.clicked.connect(self.clicked_btn_reset_synth)
        self.btn_export_synth.clicked.connect(self.clicked_export_synthesis)
        self.btn_fit_all_synth.clicked.connect(self.clicked_fit_all_synth)
        self.btn_fit_remaining_synth.clicked.connect(self.clicked_fit_remaining_synth)

        self._synth_signals = [
            (self.edit_view_window_2.textChanged, self.update_edit_view_window_2),
            (self.edit_fit_window_2.textChanged, self.update_edit_fit_window_2),
            (self.checkbox_continuum_2.stateChanged, self.clicked_checkbox_continuum_2),
            #(self.checkbox_continuum_2.stateChanged, self.synthDefaultAction),
            (self.combo_continuum_2.currentIndexChanged, self.update_continuum_order_2),
            #(self.combo_continuum_2.currentIndexChanged, self.synthDefaultAction),
            (self.edit_manual_continuum.textChanged, self.update_edit_manual_continuum),
            #(self.edit_manual_continuum.returnPressed, self.synthDefaultAction),
            (self.checkbox_vrad_tolerance_2.stateChanged, self.clicked_checkbox_vrad_tolerance_2),
            #(self.checkbox_vrad_tolerance_2.stateChanged, self.synthDefaultAction),
            (self.edit_vrad_tolerance_2.textChanged, self.update_vrad_tolerance_2),
            #(self.edit_vrad_tolerance_2.returnPressed, self.synthDefaultAction),
            (self.edit_manual_rv.textChanged, self.update_manual_rv),
            #(self.edit_manual_rv.returnPressed, self.synthDefaultAction),
            (self.checkbox_model_smoothing.stateChanged, self.clicked_checkbox_model_smoothing),
            #(self.checkbox_model_smoothing.stateChanged, self.synthDefaultAction),
            (self.edit_manual_smoothing.textChanged, self.update_manual_smoothing),
            #(self.edit_manual_smoothing.returnPressed, self.synthDefaultAction),
            (self.edit_initial_abundance_bound.textChanged, self.update_initial_abundance_bound),
            #(self.edit_initial_abundance_bound.returnPressed, self.synthDefaultAction),
            (self.btn_synthesize.clicked, self.synthesize_current_model),
            (self.checkbox_upper_limit_2.stateChanged, self.clicked_checkbox_upper_limit_2),
            (self.btn_find_upper_limit.clicked, self.clicked_btn_find_upper_limit),
            (self.btn_fit_synth.clicked, self.fit_one),
            (self.btn_fit_all_synth.clicked, self.clicked_fit_all_synth),
            (self.btn_fit_remaining_synth.clicked, self.clicked_fit_remaining_synth),
            (self.btn_update_abund_table.clicked, self.clicked_btn_update_abund_table),
            (self.btn_reset_synth.clicked, self.clicked_btn_reset_synth),
            (self.btn_export_synth.clicked, self.clicked_export_synthesis)
        ]

    def populate_filter_combo_box(self):
        if self.parent.session is None: return None
        box = self.filter_combo_box
        box.clear()
        box.addItem("All")
        box.addItem("Synthesized Lines")
        box.addItem("EW Lines")

        all_species = set([])
        for spectral_model in self.full_measurement_model.spectral_models:
            if isinstance(spectral_model, ProfileFittingModel):
                all_species.update(set(spectral_model.species))
            elif isinstance(spectral_model, SpectralSynthesisModel):
                for specie in spectral_model.species:
                    all_species.update(set(specie))
        if len(all_species)==0: return None
        all_species = np.sort(list(all_species))
        for species in all_species:
            elem = utils.species_to_element(species)
            assert species == utils.element_to_species(elem)
            box.addItem(elem)

    # E. Holmbeck added filters for Synth and EW
    def filter_combo_box_changed(self):
        elem = self.filter_combo_box.currentText()
        # Update the filter
        self.measurement_model.beginResetModel()
        if self._currently_plotted_element not in [None, "All", "", "None"]:
            try:
                self.measurement_model.delete_filter_function(self._currently_plotted_element)
            except KeyError as e:
                logger.debug(self._currently_plotted_element)
                logger.debug(e)
                logger.debug(self.measurement_model.filter_functions)
                raise            
        if elem in [None, "", "All", "None"]:
            self.element_summary_text.setText("")
        elif elem == "Synthesized Lines":
            self.element_summary_text.setText("")
            def filter_function(model):
                if isinstance(model, SpectralSynthesisModel):
                    return model.species
            self.measurement_model.add_filter_function(elem, filter_function)
        elif elem == "EW Lines":
            self.element_summary_text.setText("")
            def filter_function(model):
                if isinstance(model, ProfileFittingModel):
                    return model.species
            self.measurement_model.add_filter_function(elem, filter_function)
        else:
            species = utils.element_to_species(elem)
            def filter_function(model):
                if isinstance(model, ProfileFittingModel):
                    return species in model.species
                elif isinstance(model, SpectralSynthesisModel):
                    return np.any([species in specie for specie in model.species])
            self.measurement_model.add_filter_function(elem, filter_function)

        self._currently_plotted_element = elem
        self.measurement_model.endResetModel()
        self.summarize_current_table()
        self.refresh_plots()
        if self.measurement_model.rowCount() > 0:
            self.measurement_view.selectRow(0)
        else:
            self.measurement_view.clearSelection()
        return None

    def calculate_FeH(self):
        summary_dict = self.parent.session.summarize_spectral_models()
        # TODO using Fe I right now
        try:
            self.FeH = summary_dict[26.0][4]
        except KeyError: # No Fe measured yet
            return np.nan
        return self.FeH

    # E. Holmbeck added the synth and ew lines; TODO: make less hacky
    def summarize_current_table(self):
        elem = self.filter_combo_box.currentText()
        if elem is None or elem == "" or elem == "All":
            N = self.measurement_model.rowCount()
            self.element_summary_text.setText(f"N={N} lines")
            return None
        elif elem == "Synthesized Lines":
            filtered = []
            for line in self.parent.session.spectral_models:
                if isinstance(line, SpectralSynthesisModel): filtered.append(line)
            self.element_summary_text.setText(f"N={len(filtered)} lines")
            return None
        elif elem == "EW Lines":
            filtered = []
            for line in self.parent.session.spectral_models:
                if isinstance(line, ProfileFittingModel): filtered.append(line)
            self.element_summary_text.setText(f"N={len(filtered)} lines")
            return None
        
        summary_dict = self.parent.session.summarize_spectral_models(organize_by_element=False)
        species = utils.element_to_species(elem)
        if species not in summary_dict:
            logger.debug(f"Cannot find species {species} in summary_dict (keys={summary_dict.keys()})")
            self.element_summary_text.setText(f"ERROR {species}")
        else:
            N, abund, stddev, stderr, XH, XFe = summary_dict[species]
            text = (
                f"N={N} "
                f"A({elem})={abund:5.2f} "
                f"\u03C3({elem})={stddev:4.2f} "
                f"[{elem}/H]={XH:5.2f} "
                f"[{elem}/Fe I]={XFe:5.2f}"
            )
            self.element_summary_text.setText(text)
        
        return None

    def refresh_table(self):
        session = self.parent.session
        if session is None: return None
        #self._check_for_spectral_models()
        # self.measurement_model.beginResetModel()
        self.full_measurement_model.new_session(session)
        self.measurement_model.reset()
        # self.measurement_model.endResetModel()
        self.measurement_view.update_session(session)
        self.populate_filter_combo_box()
        self.calculate_FeH()
        return None

    def refresh_plots(self, row=None):
        self.update_spectrum_figure(True, row=row)
        return None

    def fit_all_profiles(self):
        self._check_for_spectral_models()
        current_element_index = self.filter_combo_box.currentIndex()

        # Fit all acceptable
        self.measurement_model.beginResetModel()
        num_unacceptable = 0
        for i,spectral_model in enumerate(self.full_measurement_model.spectral_models):
            if not spectral_model.is_acceptable:
                num_unacceptable += 1
                continue
            if isinstance(spectral_model, SpectralSynthesisModel):
                num_unacceptable += 1
                continue
                #try:
                #    res = spectral_model.fit()
                #except (ValueError, RuntimeError, TypeError) as e:
                #    logger.debug("Fitting error",spectral_model)
                #    logger.debug(e)
            elif isinstance(spectral_model, ProfileFittingModel):
                try:
                    res = spectral_model.fit()
                except (ValueError, RuntimeError, TypeError) as e:
                    logger.info(f"Fitting error: {spectral_model}")
        # If none are acceptable, then fit all
        if num_unacceptable == self.full_measurement_model.rowCount(None):
            logger.info("Found no acceptable spectral models, fitting all!")
            for i,spectral_model in enumerate(self.full_measurement_model.spectral_models):
                if isinstance(spectral_model, SpectralSynthesisModel):
                    continue
                    #try:
                    #    res = spectral_model.fit()
                    #except (ValueError, RuntimeError, TypeError) as e:
                    #    logger.debug("Fitting error",spectral_model)
                    #    logger.debug(e)
                elif isinstance(spectral_model, ProfileFittingModel):
                    try:
                        res = spectral_model.fit()
                    except (ValueError, RuntimeError, TypeError) as e:
                        logger.info(f"Fitting error: {spectral_model}")
                        logger.debug(e)

        self.measurement_model.endResetModel()
        self.populate_filter_combo_box()
        self.summarize_current_table()
        self.refresh_plots()
        self.filter_combo_box.setCurrentIndex(current_element_index)
        return None

    def measure_all(self):
        self._check_for_spectral_models()
        # Save this just to go back 
        current_element_index = self.filter_combo_box.currentIndex()
        try:
            current_table_index = self.measurement_view.selectedIndexes()[-1]
        except:
            current_table_index = None

        # Gets abundances and uncertainties into session
        self.measurement_model.beginResetModel()
        self.parent.session.measure_abundances()

        self.measurement_model.endResetModel()
        self.populate_filter_combo_box()
        self.summarize_current_table()
        self.refresh_plots()

        self.filter_combo_box.setCurrentIndex(current_element_index)
        if current_table_index is not None:
            try:
                self.measurement_view.selectRow(current_table_index)
            except:
                logger.debug("Could not set index")
                pass
        return None

    def fit_none(self, spectral_model):
        if not isinstance(spectral_model, SpectralSynthesisModel): return
        # E. Holmbeck added a "none" line
        extra_abundances = self.synth_abund_table_model.get_extra_abundances()
        if extra_abundances is None:
            for i, elem in enumerate(spectral_model.elements):
                abundances_none = deepcopy(spectral_model.metadata["rt_abundances"])
                for i, elem in enumerate(spectral_model.elements):
                    abundances_none[elem] = -50.0

                x, y = spectral_model.get_synth(abundances_none)
                #self.extra_spec_none.set_data([x,y])
                spectral_model.metadata["zero_abundance"] = [x,y]
    

    def _get_synthesis_max_fit_time(self):
        try:
            max_fit_time = int(self.edit_max_fit_time.text())
        except ValueError as exc:
            raise ValueError(
                "Enter a positive maximum synthesis fit time in seconds."
            ) from exc
        if max_fit_time <= 0:
            raise ValueError(
                "Enter a positive maximum synthesis fit time in seconds."
            )
        return max_fit_time

    def fit_one(self):
        """
        Fit the currently selected spectral model.
        """
        spectral_model, proxy_index, index = self._get_selected_model(True)
        if spectral_model is None: return None
        max_fit_time = None
        if isinstance(spectral_model, SpectralSynthesisModel):
            try:
                max_fit_time = self._get_synthesis_max_fit_time()
            except ValueError as e:
                self.parent.statusbar.showMessage(str(e), 5000)
                return None

        self.btn_fit_synth.setEnabled(False)
        self.parent.statusbar.showMessage(
            f"Fitting synthesis model at {spectral_model.wavelength:.5f} Angstroms..."
        )
        QtWidgets.QApplication.processEvents()

        def progress_callback(message):
            self.parent.statusbar.showMessage(message)
            QtWidgets.QApplication.processEvents()

        try:
            if isinstance(spectral_model, SpectralSynthesisModel):
                res = spectral_model.fit(
                    progress_callback=progress_callback,
                    max_fit_time=max_fit_time)
            else:
                res = spectral_model.fit()
        except TimeoutError as e:
            logger.info(f"Synthesis fit timed out: {e}")
            self.parent.statusbar.showMessage(
                f"Fit timed out after {max_fit_time} seconds; previous result kept.",
                5000
            )
            return None
        except (ValueError, RuntimeError, TypeError) as e:
            logger.info(f"Fitting error: {spectral_model}")
            logger.info(e)
            self.parent.statusbar.showMessage(
                f"Fit failed: {e}",
                5000
            )
            return None
        finally:
            self.btn_fit_synth.setEnabled(True)
            QtWidgets.QApplication.processEvents()

        self.measurement_view.update_row(proxy_index.row())
        self.summarize_current_table()
        self.update_fitting_options()
        self.fit_none(spectral_model)
        self.refresh_plots()
        uncertainty_timed_out = (
            isinstance(spectral_model, SpectralSynthesisModel)
            and res is not None
            and res[2].get("uncertainty_timed_out", False)
        )
        if uncertainty_timed_out:
            self.parent.statusbar.showMessage(
                f"Fit completed for {spectral_model.wavelength:.5f} Angstroms; "
                "uncertainty estimation exceeded the time limit.",
                8000
            )
        else:
            self.parent.statusbar.showMessage(
                f"Fit completed for {spectral_model.wavelength:.5f} Angstroms", 5000
            )
        
        if self.parent.session.setting("bring_to_top_after_fit", False):
            self.parent.raise_()
            self.parent.activateWindow()
            self.parent.showNormal()

        self.figure.draw()
        return None

    def measure_one(self):
        spectral_model, proxy_index, index = self._get_selected_model(True)
        if spectral_model is None: return None

        self.parent.session.measure_abundances([spectral_model])

        self.measurement_view.update_row(proxy_index.row())
        self.summarize_current_table()
        self.update_fitting_options()
        self.refresh_plots()
        return None

    def synthesize_current_model(self):
        # When we get selected model, it erases the extra_abundances.
        # So let's cache it then put it back in...
        extra_abundances = self.synth_abund_table_model.get_extra_abundances()
        spectral_model, proxy_index, index = self._get_selected_model(True)
        
        if spectral_model is None: return None
        spectral_model.update_fit_after_parameter_change()
        self.measurement_view.update_row(proxy_index.row())
        self.summarize_current_table()
        self.update_fitting_options()
        #self.refresh_plots()
        self.update_spectrum_figure(redraw=True,reset_limits=False)
        ### TODO
        try:
            fitted_result = spectral_model.metadata["fitted_result"]
        except:
            pass
        else:
            if extra_abundances is not None:
                logger.debug(extra_abundances)
                abundances1 = deepcopy(spectral_model.metadata["rt_abundances"])
                for i, elem in enumerate(spectral_model.elements):
                    abundances1[elem] = fitted_result[-1]["abundances"][i]
                abundances2 = deepcopy(abundances1)
                for elem, abunddiff in extra_abundances[0].items():
                    abundances1[elem] += abunddiff
                    self.synth_abund_table_model.extra_abundances[elem][0] = abunddiff
                for elem, abunddiff in extra_abundances[1].items():
                    abundances2[elem] += abunddiff
                    self.synth_abund_table_model.extra_abundances[elem][1] = abunddiff
                if extra_abundances[0]:
                    x, y = spectral_model.get_synth(abundances1)
                    self.extra_spec_1.set_data([x,y])
                if extra_abundances[1]:
                    x, y = spectral_model.get_synth(abundances2)
                    self.extra_spec_2.set_data([x,y])
            # E. Holmbeck added a "none" line
            self.fit_none(spectral_model)
            self.figure.draw()

                
        return None
        
    def _check_for_spectral_models(self):
        for sm in self.parent.session.metadata.get("spectral_models", []):
            if sm.use_for_stellar_composition_inference: break
        else:
            reply = QtWidgets.QMessageBox.information(self,
                "No spectral models found",
                "No spectral models are currently associated with the "
                "determination of chemical abundances.\n\n"
                "Click 'OK' to load the transitions manager.")
            if reply == QtWidgets.QMessageBox.Ok:
                # Load line list manager.
                # Make sure callbacks are included in ui_mainwindow too!
                dialog = TransitionsDialog(self.parent.session,
                    callbacks=[self.parent.transition_dialog_callback])
                dialog.exec()

                # Do we even have any spectral models now?
                for sm in self.parent.session.metadata.get("spectral_models", []):
                    if sm.use_for_stellar_composition_inference: break
                else:
                    return False
            else:
                return False
        return True


    def _get_selected_model(self, full_output=False):
        try:
            proxy_index = self.measurement_view.selectionModel().selectedRows()[-1]
        except IndexError:
            return (None, None, None) if full_output else None
        source_index = self.measurement_model.mapToSource(proxy_index)
        if not source_index.isValid():
            return (None, None, None) if full_output else None
        index = source_index.row()
        spectral_models = self.parent.session.metadata.get("spectral_models", [])
        if not 0 <= index < len(spectral_models):
            return (None, None, None) if full_output else None
        model = self.parent.session.metadata["spectral_models"][index]
        return (model, proxy_index, index) if full_output else model

    def selected_model_changed(self, **kwargs):
        self.update_fitting_options(**kwargs)
        self.update_spectrum_figure(True, **kwargs)
        return None

    def update_spectrum_figure(self, redraw=False, reset_limits=True, row=None,
                               selected_model=None, clear_extra=True):
        ## If synthesis, label selected lines
        if clear_extra:
            self.extra_spec_1.set_data([[np.nan], [np.nan]])
            self.extra_spec_2.set_data([[np.nan], [np.nan]])
        #self.extra_spec_none.set_data([[np.nan], [np.nan]])
        
        if selected_model is None:
            try:
                if row==None:
                    selected_model = self._get_selected_model()
                else:
                    selected_model = self.parent.session.metadata["spectral_models"][row]
            except IndexError:
                selected_transitions = None
                label_rv = None
        
            else:
                if isinstance(selected_model, SpectralSynthesisModel):
                    selected_elem = self.synth_abund_table.get_selected_element()
                    if selected_elem is not None:
                        transitions = selected_model.transitions
                        ii = np.logical_or(transitions["elem1"] == selected_elem,
                                           transitions["elem2"] == selected_elem)
                        if np.sum(ii) != 0:
                            selected_transitions = transitions[ii]
                            redraw=True # force redraw
                            reset_limits=False
                            label_rv = selected_model.metadata["manual_rv"]
                        else:
                            selected_transitions = None
                            label_rv = None
                    else:
                        selected_transitions = None
                        label_rv = None
                else:
                    selected_transitions = None
                    label_rv = None
        
        else:
            selected_elem = selected_model.elements[0]
            if selected_elem is not None:
                transitions = selected_model.transitions
                ii = np.logical_or(transitions["elem1"] == selected_elem,
                                   transitions["elem2"] == selected_elem)
                if np.sum(ii) != 0:
                    selected_transitions = transitions[ii]
                    redraw=True # force redraw
                    reset_limits=True
                    try:
                        label_rv = selected_model.metadata["manual_rv"]
                    except KeyError:
                        label_rv = None
                else:
                    selected_transitions = None
                    label_rv = None
            else:
                selected_transitions = None
                label_rv = None
            
        # Update figure
        self.figure.update_spectrum_figure(redraw=redraw,
                                           reset_limits=reset_limits,
                                           label_transitions=selected_transitions,
                                           label_rv=label_rv)


    def update_fitting_options(self, selected_model=None):
        if selected_model is None:
            try:
                selected_model = self._get_selected_model()
            except IndexError:
                return None
        if selected_model is None: return None
    
        if isinstance(selected_model, ProfileFittingModel):
            # Disconnect signals so it doesn't automatically fit
            self._disconnect_profile_signals()
            
            self.opt_tabs.setTabEnabled(0, True)
            self.opt_tabs.setCurrentIndex(0)

            # Increase view window by 2 percent for ease of masking edges
            self.edit_view_window.setText(f"{selected_model.metadata['window'] * 1.02}")
            self.edit_fit_window.setText(f"{selected_model.metadata['window']}")

            # Continuum order.
            continuum_order = selected_model.metadata["continuum_order"]
            if continuum_order < 0:
                self.checkbox_continuum.setChecked(False)
                self.combo_continuum.setEnabled(False)
            else:
                self.checkbox_continuum.setChecked(True)
                self.combo_continuum.setEnabled(True)
                self.combo_continuum.setCurrentIndex(continuum_order)

            # Radial velocity tolerance.
            vrad_tolerance = selected_model.metadata.get("velocity_tolerance", None)
            if vrad_tolerance is None:
                self.checkbox_vrad_tolerance.setChecked(False)
                self.edit_vrad_tolerance.setEnabled(False)
            else:
                self.checkbox_vrad_tolerance.setChecked(True)
                self.edit_vrad_tolerance.setEnabled(True)
                self.edit_vrad_tolerance.setText(f"{vrad_tolerance}")

            # Wavelength tolerance
            tolerance = selected_model.metadata.get("wavelength_tolerance", None)
            if tolerance is None:
                self.checkbox_wavelength_tolerance.setChecked(False)
                self.edit_wavelength_tolerance.setText("")
            else:
                self.checkbox_wavelength_tolerance.setChecked(True)
                self.edit_wavelength_tolerance.setText(
                    f"{tolerance}")

            self.checkbox_use_central_weighting.setChecked(
                selected_model.metadata["central_weighting"])

            self.combo_profile.setCurrentIndex(
                ["gaussian", "lorentzian", "voigt"].index(
                    selected_model.metadata["profile"]))

            self.edit_detection_sigma.setText(f"{selected_model.metadata['detection_sigma']}")
            self.edit_detection_pixels.setText(f"{selected_model.metadata['detection_pixels']}")

            try:
                # HACK
                self.checkbox_use_antimasks.setChecked(
                    selected_model.metadata["antimask_flag"])
            except KeyError: # HACK Old SMH sessions will not load with antimask_flag
                self.checkbox_use_antimasks.setChecked(False)

            try:
                # HACK
                self.checkbox_upper_limit.setChecked(
                    selected_model.is_upper_limit)
            except KeyError: # HACK Old SMH sessions may not have upper limit flag
                self.checkbox_upper_limit.setChecked(False)

            # Reconnect signals
            self._connect_profile_signals()
        else:
            self.opt_tabs.setTabEnabled(0, False)

        # Synthesis options.
        if isinstance(selected_model, SpectralSynthesisModel):
            # Disconnect signals so it doesn't automatically fit
            self._disconnect_profile_signals()

            self.opt_tabs.setTabEnabled(1, True)
            self.opt_tabs.setCurrentIndex(1)

            #self.edit_view_window_2.setText("{}".format(selected_model.metadata["window"]))
            self.edit_fit_window_2.setText(f"{selected_model.metadata['window']}")

            # Continuum order.
            continuum_order = selected_model.metadata["continuum_order"]
            if continuum_order < 0:
                self.checkbox_continuum_2.setChecked(False)
                self.combo_continuum_2.setEnabled(False)
                self.edit_manual_continuum.setEnabled(True)
            else:
                self.checkbox_continuum_2.setChecked(True)
                self.combo_continuum_2.setEnabled(True)
                self.combo_continuum_2.setCurrentIndex(continuum_order)
                self.edit_manual_continuum.setEnabled(False)
            self.edit_manual_continuum.setText(
                f"{selected_model.metadata['manual_continuum']}")

            # Radial velocity tolerance.
            vrad_tolerance = selected_model.metadata.get("velocity_tolerance", None)
            if vrad_tolerance is None:
                self.checkbox_vrad_tolerance_2.setChecked(False)
                self.edit_vrad_tolerance_2.setEnabled(False)
                self.edit_manual_rv.setEnabled(True)
            else:
                self.checkbox_vrad_tolerance_2.setChecked(True)
                self.edit_vrad_tolerance_2.setEnabled(True)
                self.edit_vrad_tolerance_2.setText(f"{vrad_tolerance}")
                self.edit_manual_rv.setEnabled(False)
            self.edit_manual_rv.setText(f"{selected_model.metadata['manual_rv']:.4f}")

            self.edit_initial_abundance_bound.setText(
                f"{selected_model.metadata['initial_abundance_bounds']}")
            
            if selected_model.metadata["smoothing_kernel"]:
                self.checkbox_model_smoothing.setChecked(True)
                self.edit_manual_smoothing.setEnabled(False)
            else:
                self.checkbox_model_smoothing.setChecked(False)
                self.edit_manual_smoothing.setEnabled(True)
            self.edit_manual_smoothing.setText(
                f"{selected_model.metadata['manual_sigma_smooth']:.4f}")

            # sigma smooth tolerance needs implementing.
            self.synth_abund_table_model.load_new_model(selected_model)

            try:
                # HACK
                self.checkbox_upper_limit_2.setChecked(
                    selected_model.is_upper_limit)
            except KeyError: # HACK Old SMH sessions may not have upper limit flag
                self.checkbox_upper_limit_2.setChecked(False)

            # Reconnect signals
            self._connect_profile_signals()
        else:
            self.opt_tabs.setTabEnabled(1, False)

        return None

    ###############################
    # FITTING OPTION UPDATE METHODS
    ###############################

    ### Profile update
    def update_edit_view_window(self):
        """ The wavelength window was updated """
        try:
            window = float(self.edit_view_window.text())
        except:
            return None
        else:
            transitions = self._get_selected_model().transitions
            xlim = (transitions["wavelength"][0] - window,
                    transitions["wavelength"][-1] + window)
            self.ax_spectrum.set_xlim(xlim)
            self.ax_residual.set_xlim(xlim)
            self.figure.reset_zoom_limits()
            self.figure.draw()
        return None
    def update_edit_fit_window(self):
        """ The wavelength window was updated """
        model = self._get_selected_model()
        try:
            window = float(self.edit_fit_window.text())
        except:
            return None
        else:
            model.metadata["window"] = window
        transitions = self._get_selected_model().transitions
        xlim = (transitions["wavelength"][0] - window,
                transitions["wavelength"][-1] + window)
        self.ax_spectrum.set_xlim(xlim)
        self.ax_residual.set_xlim(xlim)
        self.figure.reset_zoom_limits()
        self.figure.draw()
        return None
    def clicked_checkbox_continuum(self):
        """ The checkbox for modeling the continuum was clicked. """
        if self.checkbox_continuum.isChecked():
            self.combo_continuum.setEnabled(True)
            self.update_continuum_order()
        else:
            self._get_selected_model().metadata["continuum_order"] = -1
            self.combo_continuum.setEnabled(False)
        return None
    def update_continuum_order(self):
        """ The continuum order to use in model fitting was changed. """
        self._get_selected_model().metadata["continuum_order"] \
            = int(self.combo_continuum.currentText())
        return None
    def clicked_checkbox_vrad_tolerance(self):
        """ The checkbox for velocity tolerance was clicked. """
        if self.checkbox_vrad_tolerance.isChecked():
            self.edit_vrad_tolerance.setEnabled(True)
            self.update_vrad_tolerance()
        else:
            self.edit_vrad_tolerance.setEnabled(False)
            self._get_selected_model().metadata["velocity_tolerance"] = None
        return None
    def update_vrad_tolerance(self):
        """ The tolerance on radial velocity was updated. """
        try:
            value = float(self.edit_vrad_tolerance.text())
        except:
            value = None
        self._get_selected_model().metadata["velocity_tolerance"] = value
        return None
    def update_combo_profile(self):
        """ Update the profile that is used for fitting atomic transitions. """
        self._get_selected_model().metadata["profile"] \
            = self.combo_profile.currentText().lower()
        return None
    def update_detection_sigma(self):
        """ The detection sigma for nearby lines has been updated. """
        try:
            value = float(self.edit_detection_sigma.text())
        except:
            value = None
        self._get_selected_model().metadata["detection_sigma"] = value
        return None
    def update_detection_pixels(self):
        """ The number of pixels to qualify a detection has been updated. """
        try:
            value = int(self.edit_detection_pixels.text())
        except:
            value = None
        self._get_selected_model().metadata["detection_pixels"] = value
        return None
    def clicked_checkbox_use_central_weighting(self):
        """ The checkbox to use central weighting has been clicked. """
        self._get_selected_model().metadata["central_weighting"] \
            = self.checkbox_use_central_weighting.isChecked()
        return None
    def clicked_checkbox_use_antimasks(self):
        """ The checkbox to use antimasks has been clicked. """
        # TODO
        self._get_selected_model().metadata["antimask_flag"] \
            = self.checkbox_use_antimasks.isChecked()
        return None
    def clicked_checkbox_wavelength_tolerance(self):
        """ The checkbox to set a wavelength tolerance has been clicked. """
        if self.checkbox_wavelength_tolerance.isChecked():
            self.edit_wavelength_tolerance.setEnabled(True)
            self.update_wavelength_tolerance()
        else:
            self.edit_wavelength_tolerance.setEnabled(False)
            self._get_selected_model().metadata["wavelength_tolerance"] = None
        return None
    def update_wavelength_tolerance(self):
        """ The wavelength tolerance for a profile centroid has been updated. """
        try:
            value = float(self.edit_wavelength_tolerance.text())
        except:
            value = None
        self._get_selected_model().metadata["wavelength_tolerance"] = value
        return None
    def clicked_checkbox_upper_limit(self):
        """ The checkbox to set as upper limit has been clicked. """
        spectral_model, proxy_index, index = self._get_selected_model(True)
        spectral_model.is_upper_limit = self.checkbox_upper_limit.isChecked()
        self.measurement_view.update_row(proxy_index.row())
        self.summarize_current_table()
        self.refresh_plots()
        return None
    def clicked_btn_clear_masks(self):
        spectral_model = self._get_selected_model()
        spectral_model.metadata["mask"] = []
        spectral_model.metadata.pop("fitted_result", None)
        self.fit_one()
        return None
    def clicked_btn_reset_synth(self):
        spectral_model = self._get_selected_model()
        spectral_model.metadata["mask"] = []
        spectral_model.metadata.pop("fitted_result", None)
        # self.fit_one()
        self.refresh_plots()
        return None

    ### Synthesis update
    def update_edit_view_window_2(self):
        """ The wavelength window was updated """
        try:
            window = float(self.edit_view_window_2.text())
        except:
            return None
        else:
            transitions = self._get_selected_model().transitions
            xlim = (transitions["wavelength"][0] - window,
                    transitions["wavelength"][-1] + window)
            self.ax_spectrum.set_xlim(xlim)
            self.ax_residual.set_xlim(xlim)
            self.figure.reset_zoom_limits()
            self.figure.draw()
        return None
    def update_edit_fit_window_2(self):
        """ The wavelength window was updated """
        model = self._get_selected_model()
        try:
            window = float(self.edit_fit_window_2.text())
        except:
            return None
        else:
            model.metadata["window"] = window
        return None
    def clicked_checkbox_continuum_2(self):
        """ The checkbox for modeling the continuum was clicked. """
        if self.checkbox_continuum_2.isChecked():
            self.combo_continuum_2.setEnabled(True)
            self.update_continuum_order()
            self.edit_manual_continuum.setEnabled(False)
        else:
            self._get_selected_model().metadata["continuum_order"] = -1
            self.combo_continuum_2.setEnabled(False)
            self.edit_manual_continuum.setEnabled(True)
        return None
    def update_continuum_order_2(self):
        """ The continuum order to use in model fitting was changed. """
        self._get_selected_model().metadata["continuum_order"] \
            = int(self.combo_continuum_2.currentText())
        return None
    def update_edit_manual_continuum(self):
        try:
            value = float(self.edit_manual_continuum.text())
        except:
            value = None
        else:
            selected_model = self._get_selected_model()
            selected_model.metadata["manual_continuum"] = value
            selected_model.update_fit_after_parameter_change(synthesize=False)
            self.update_spectrum_figure(redraw=True)
        return None
    def clicked_checkbox_vrad_tolerance_2(self):
        """ The checkbox for velocity tolerance was clicked. """
        if self.checkbox_vrad_tolerance_2.isChecked():
            self.edit_vrad_tolerance_2.setEnabled(True)
            self.update_vrad_tolerance_2()
            self.edit_manual_rv.setEnabled(False)
        else:
            self.edit_vrad_tolerance_2.setEnabled(False)
            self._get_selected_model().metadata["velocity_tolerance"] = None
            self.edit_manual_rv.setEnabled(True)
        return None
    def update_vrad_tolerance_2(self):
        """ The tolerance on radial velocity was updated. """
        try:
            value = float(self.edit_vrad_tolerance_2.text())
        except:
            value = None
        self._get_selected_model().metadata["velocity_tolerance"] = value
        return None
    def update_manual_rv(self):
        try:
            value = float(self.edit_manual_rv.text())
        except:
            value = None
        else:
            selected_model = self._get_selected_model()
            selected_model.metadata["manual_rv"] = value
            selected_model.update_fit_after_parameter_change(synthesize=False)
            self.update_spectrum_figure(redraw=True)
        return None
    def update_initial_abundance_bound(self):
        """ The initial abundance bound has been updated. """
        try:
            value = float(self.edit_initial_abundance_bound.text())
        except:
            value = None
        else:
            self._get_selected_model().metadata["initial_abundance_bounds"] \
            = value
        return None
    def clicked_checkbox_model_smoothing(self):
        """ The checkbox to smooth the model spectrum has been clicked. """
        if self.checkbox_model_smoothing.isChecked():
            self._get_selected_model().metadata["smoothing_kernel"] = True
            self.edit_manual_smoothing.setEnabled(False)
        else:
            self._get_selected_model().metadata["smoothing_kernel"] = False
            self.edit_manual_smoothing.setEnabled(True)
        return None
    def update_manual_smoothing(self):
        try:
            value = float(self.edit_manual_smoothing.text())
        except:
            value = None
        else:
            selected_model = self._get_selected_model()
            selected_model.metadata["manual_sigma_smooth"] = value
            selected_model.update_fit_after_parameter_change(synthesize=False)
            self.update_spectrum_figure(redraw=True)
        return None
    def clicked_checkbox_upper_limit_2(self):
        """ The checkbox to set as upper limit has been clicked. """
        spectral_model, proxy_index, index = self._get_selected_model(True)
        spectral_model.is_upper_limit = self.checkbox_upper_limit_2.isChecked()
        self.measurement_view.update_row(proxy_index.row())
        self.summarize_current_table()
        self.fit_none(spectral_model)
        self.refresh_plots()
        return None
    def clicked_btn_find_upper_limit(self):
        """ The button to find an upper limit has been clicked. """
        spectral_model, proxy_index, index = self._get_selected_model(True)
        # Find the upper limit 
        try:
            sigma = round(float(self.edit_ul_sigma.text()),1)
        except:
            logger.debug("Invalid sigma for finding limit")
            return None
        # E. Holmbeck changed start_at_current from True to False
        upper_limit = spectral_model.find_upper_limit(sigma=sigma, start_at_current=True)
        # Refresh GUI
        self.measurement_view.update_row(proxy_index.row())
        self.summarize_current_table()
        self.update_fitting_options()
        self.fit_none(spectral_model)
        self.refresh_plots()
        return None
        
    def clicked_btn_update_abund_table(self,row=None):
        if row is None or not row:
            selected_model = self._get_selected_model()
        else:
            selected_model = self.parent.session.metadata["spectral_models"][row]
        
        if selected_model is None: return None
        assert isinstance(selected_model, SpectralSynthesisModel), selected_model
        summary_dict = self.parent.session.summarize_spectral_models(organize_by_element=True)
        
        self.synth_abund_table.model().beginResetModel()

        # Fill in fixed abundances
        for elem in selected_model.metadata["rt_abundances"]:
            try:
                selected_model.metadata["rt_abundances"][elem] = summary_dict[elem][1]
            except KeyError:
                selected_model.metadata["rt_abundances"][elem] = np.nan

        # Fill in fixed abundances
        try:
            fitted_result = selected_model.metadata["fitted_result"]
        except KeyError:
            logger.info(f"Run at least one fit before setting abundances of fitted element {elem}!")
        else:
            for i,elem in enumerate(selected_model.elements):
                try:
                    abund = summary_dict[elem][1]
                except KeyError:
                    logger.warning(f"No abundance found for {elem}, using nan")
                    abund = np.nan
                key = f"log_eps({elem})"
                fitted_result[0][key] = abund
                fitted_result[2]["abundances"][i] = abund

        self.synth_abund_table.model().endResetModel()

        logger.debug(summary_dict)
        return None

    def clicked_export_synthesis(self):
        ## Get current spectral model, make sure it is a synthesis
        spectral_model = self._get_selected_model()
        if not isinstance(spectral_model, SpectralSynthesisModel): 
            logger.info("Must select a synthesis spectral model to export")
            return
        extra_abundances = self.synth_abund_table_model.get_extra_abundances()
        try:
            fitted_result = spectral_model.metadata["fitted_result"]
        except KeyError:
            fitted_result = None

        base_abundances = None
        if fitted_result is not None:
            base_abundances = deepcopy(spectral_model.metadata["rt_abundances"])
            for elem, abundance in zip(
                spectral_model.elements, fitted_result[-1]["abundances"]
            ):
                base_abundances[elem] = abundance

        synthesis_suffix = (
            f"{base_abundances[spectral_model.elements[0]]:.2f}"
            if base_abundances is not None
            else None
        )
        export_names = [
            ("Synthesis", self.parent._default_filename(f"synthesis_{synthesis_suffix}.txt")),
            ("Data", self.parent._default_filename("synthesis_data.txt")),
            ("Parameters", self.parent._default_filename("synthesis_parameters.txt")),
            ("Line list", self.parent._default_filename("synthesis_linelist.txt")),
            ("Zero-abundance synthesis", self.parent._default_filename("synthesis_0.00.txt")),
        ]
        delta_scenarios = (
            [
                (i, abundances)
                for i, abundances in enumerate(extra_abundances or (), 1)
                if abundances
            ]
            if base_abundances is not None
            else []
        )
        if base_abundances is not None and extra_abundances is not None:
            used_filenames = {
                os.path.basename(filename) for _, filename in export_names
            }
            for i, abundances in delta_scenarios:
                elem, abundance_delta = sorted(abundances.items())[0]
                abundance = base_abundances[elem]
                if np.isnan(abundance):
                    abundance = -9.0
                else:
                    abundance += abundance_delta
                suffix = f"{abundance:.2f}"
                filename = f"synthesis_{suffix}.txt"
                if filename in used_filenames:
                    filename = f"synthesis_{suffix}_delta{i}.txt"
                used_filenames.add(filename)
                export_names.append(
                    (f"Delta synthesis {suffix}", self.parent._default_filename(filename))
                )

        default_directory = os.path.dirname(
            self.parent._default_filename("synthesis.txt")
        ) or "."
        directory = QtWidgets.QFileDialog.getExistingDirectory(
            self, "Select synthesis export directory", default_directory
        )
        if not directory:
            return

        default_paths = [
            (label, os.path.join(directory, filename))
            for label, filename in export_names
        ]
        file_list = "\n".join(
            f"  {label}: {os.path.basename(path)}"
            for label, path in default_paths
        )
        message = QtWidgets.QMessageBox(self)
        message.setWindowTitle("Export synthesis files")
        message.setText("Use these filenames in the selected directory?")
        message.setInformativeText(file_list)
        use_defaults = message.addButton(
            "Use Default Names", QtWidgets.QMessageBox.AcceptRole
        )
        choose_individually = message.addButton(
            "Choose Individually", QtWidgets.QMessageBox.DestructiveRole
        )
        message.addButton(QtWidgets.QMessageBox.Cancel)
        message.exec()

        if message.clickedButton() is use_defaults:
            paths = [path for _, path in default_paths]
        elif message.clickedButton() is choose_individually:
            paths = []
            filters = (
                "Text file (*.txt);;All files (*)",
                "Text data (*.txt);;All files (*)",
                "Text data (*.txt);;All files (*)",
                "Text line list (*.txt);;All files (*)",
            )
            for (label, default_path), file_filter in zip(
                default_paths[:4], filters
            ):
                path, _ = QtWidgets.QFileDialog.getSaveFileName(
                    self, f"Enter {label.lower()} output filename",
                    default_path, file_filter
                )
                if not path:
                    return
                paths.append(path)
            for label, default_path in default_paths[4:]:
                path, _ = QtWidgets.QFileDialog.getSaveFileName(
                    self, f"Enter {label.lower()} output filename",
                    default_path, "Text file (*.txt);;All files (*)"
                )
                if not path:
                    return
                paths.append(path)
        else:
            return

        synth_path, data_path, param_path, linelist_path = paths[:4]
        zero_abundance_path = paths[4]
        delta_paths = []
        for (i, abundances), delta_path in zip(delta_scenarios, paths[5:]):
            delta_paths.append((i, delta_path, abundances))

        ## Export
        spectral_model.export_fit(synth_path, data_path, param_path)
        spectral_model.export_line_list(linelist_path)
        if base_abundances is None:
            logger.info(
                "Please run a fit/synthesis before exporting zero-abundance or delta-abundance(s)."
            )
        else:
            zero_abundances = deepcopy(base_abundances)
            for elem in spectral_model.elements:
                zero_abundances[elem] = -50.0
            x, y = spectral_model.get_synth(zero_abundances)
            Spectrum1D(x, y, np.ones(len(x))).write(zero_abundance_path)
            for i, delta_path, abundances in delta_paths:
                delta_abundances = deepcopy(base_abundances)
                for elem, abunddiff in abundances.items():
                    delta_abundances[elem] += abunddiff
                x, y = spectral_model.get_synth(delta_abundances)
                Spectrum1D(x, y, np.ones(len(x))).write(delta_path)
        exported_paths = [synth_path, data_path, param_path, linelist_path]
        if base_abundances is not None:
            exported_paths.append(zero_abundance_path)
            exported_paths.extend(path for _, path, _ in delta_paths)
        logger.info(f"Exported to {', '.join(exported_paths)}")
        return
    
    # E. Holmbeck added
    def clicked_fit_all_synth(self, skip_message=False):
        try:
            max_fit_time = self._get_synthesis_max_fit_time()
        except ValueError as e:
            self.parent.statusbar.showMessage(str(e), 5000)
            return None

        self.parent.begin_operation(
            "Synthesis fitting", "Preparing synthesis batch"
        )
        num_models = 0
        for sm in self.parent.session.metadata.get("spectral_models", []):
            if isinstance(sm, SpectralSynthesisModel) and sm.is_acceptable==self.acceptables_only: num_models += 1

        if not skip_message:            
            time_estimate = num_models * 10.0
            if time_estimate >= 60:
                units = "minutes"
                time_estimate /= 60
            else: units = "seconds"

            reply = QtWidgets.QMessageBox.question(self, "Warning!", 
                f"Are you sure you want to re-synthesize all {num_models:.0f} acceptable lines?"\
              + f" This will take about {np.around(time_estimate,0):.0f} {units:}, but this may be faster or slower depending on your machine.", 
                QtWidgets.QMessageBox.Yes, QtWidgets.QMessageBox.No)
    
            if not reply==QtWidgets.QMessageBox.Yes:
                self.parent.end_operation(
                    "Synthesis fitting", "Synthesis batch cancelled"
                )
                return None

        start_time = time.time()
        self.parent.report_stage(
            "Synthesis fitting",
            f"Re-fitting {num_models} synthesis model{'' if num_models == 1 else 's'}"
        )
        # TODO: HACKY!
        row_count = -1
        attempted = 0
        completed = 0
        timed_out = 0
        for sm in self.parent.session.metadata.get("spectral_models", []):
            row_count+=1
            if not isinstance(sm, SpectralSynthesisModel): continue
            if sm.is_acceptable!=self.acceptables_only: continue
            attempted += 1
            self.parent.report_stage(
                "Synthesis fitting",
                f"Re-fitting model {attempted} of {num_models} at {sm.wavelength:.2f} Angstroms"
            )
            print(f"Re-fitting model {attempted} of {num_models} at {sm.wavelength:.2f} Angstroms")
            self.clicked_btn_update_abund_table(row=row_count)
            try:
                res = sm.fit(max_fit_time=max_fit_time)
            except ValueError as e:
                logger.info("Please have at least one abundance for an element, otherwise, I'll skip it!")
                logger.info(e)
                continue
            except TimeoutError as e:
                timed_out += 1
                logger.info(
                    f"Synthesis fit timed out at {sm.wavelength:.5f} Angstroms: {e}"
                )
                self.parent.report_stage(
                    "Synthesis fitting",
                    f"Timed out at {sm.wavelength:.5f} Angstroms; continuing batch"
                )
                continue
            except RuntimeError as e:
                logger.info("Fitting error")
                logger.info(e)
                self.acceptables_only = True
                self.parent.end_operation(
                    "Synthesis fitting",
                    "Synthesis batch stopped after fitting error"
                )
                return None
            self.summarize_current_table()
            self.update_fitting_options()
            self.refresh_plots(row_count)
            self.fit_none(sm)
            completed += 1
        
        end_time = time.time()
        duration = end_time - start_time
        minutes,seconds = divmod(duration,60)
        time_string = ''
        if minutes > 0:
            time_string += f"{minutes:.0f} minutes and "
        time_string += f"{np.around(seconds,0):.0f} seconds"
        
        timeout_summary = (
            f" {timed_out} model(s) timed out." if timed_out else ""
        )
        QtWidgets.QMessageBox.information(
            self, "Done!", f"Done! That took {time_string}.{timeout_summary}"
        )
        
        self.acceptables_only = True
        batch_message = f"Synthesis batch completed ({completed})"
        if timed_out:
            batch_message += f"; {timed_out} timed out"
        self.parent.end_operation(
            "Synthesis fitting", batch_message
        )
        return None

    def clicked_fit_remaining_synth(self):
        """
        Fit all remaining synth lines that are not acceptable.
        """
        num_models = 0
        for sm in self.parent.session.metadata.get("spectral_models", []):
            if not sm.is_acceptable and isinstance(sm, SpectralSynthesisModel): num_models += 1
        
        time_estimate = num_models * 10.0
        if time_estimate >= 60:
            units = "minutes"
            time_estimate /= 60
        else: units = "seconds"
        
        line_or_lines = 's' if num_models>0 else ''

        reply = QtWidgets.QMessageBox.question(self, "Warning!", 
            f"You have chosen to synthesize {num_models:.0f} remaining line{line_or_lines:}."\
            + f" This will take about {np.around(time_estimate,0):.0f} {units:}, but this may be faster or slower depending on your machine. Continue?", 
            QtWidgets.QMessageBox.Yes, QtWidgets.QMessageBox.No)
        if not reply==QtWidgets.QMessageBox.Yes:
            return None

        logger.info("Re-fitting all synth lines.")
        self.acceptables_only = False
        self.clicked_fit_all_synth(skip_message=True)
    
    
    def refresh_current_model(self):
        spectral_model, proxy_index, index = self._get_selected_model(True)
        if spectral_model is None: return None
        self.measurement_view.update_row(proxy_index.row())
        self.update_fitting_options()

    def key_press_selectcheck(self, event):
        if event.key is None:
            return None

        key = event.key.lower()
        if key in ("a", "r", "u", "f") or event.key == " ":
            model, proxy_index, index = self._get_selected_model(True)
            if model is None:
                return None

            if key == "a":
                model.is_acceptable = True
            elif key == "r":
                model.is_acceptable = False
            elif key == "u":
                model.is_upper_limit = not model.is_upper_limit
            elif key == "f":
                model.user_flag = not model.user_flag
            elif key == " ":
                self.fit_one()
                return None

            self.measurement_view.update_row(proxy_index.row())
            self.update_fitting_options()
            self.update_spectrum_figure(redraw=True)
            return None

        if event.key not in ["up","down","j", "J", "k", "K"]: return None
        try:
            proxy_index_row = self.measurement_view.selectionModel().selectedRows()[-1].row()
        except IndexError:
            return None
        if event.key in ["up", "j", "J"]: proxy_index_row -= 1
        if event.key in ["down", "k", "K"]: proxy_index_row += 1
        self.measurement_view.selectRow(proxy_index_row)
        return None
    
    def key_press_automask_sigma(self, event):
        if event.key in ["9","0"]:
            selected_model, proxy_index, index = self._get_selected_model(True)
            if not isinstance(selected_model, ProfileFittingModel): return None
            if event.key == "0":
                selected_model.metadata["detection_sigma"] += 0.5
            elif event.key == "9":
                selected_model.metadata["detection_sigma"] -= 0.5
            self.fit_one()

class SynthesisAbundanceTableView(QtWidgets.QTableView):
    """
    Make a small table view
    """
    def sizeHint(self):
        return QtCore.QSize(100,100)
    def minimumSizeHint(self):
        return QtCore.QSize(100,0)
    def get_selected_element(self):
        try:
            index = self.selectionModel().selectedIndexes()
            if len(index)==0: return None
            index = index[-1]
            elem = self.model().elem_order[index.row()]
            return elem
        except:
            logger.exception("Could not get selected element")
            return None

class SynthesisAbundanceTableModel(QtCore.QAbstractTableModel):
    """
    Editable table of abundances to synthesize
    """
    def __init__(self, parent, *args):
        super(SynthesisAbundanceTableModel, self).__init__(parent, *args)
        self.parent = parent
        self.spectral_model = None
        self.elem_order = None
        self.num_fit_elems = 0
        # Extra synthesis table info
        self.extra_abundances = {}

    def load_new_model(self, spectral_model):
        """
        Call this to reset the table with a new spectral model
        """
        self.parent.calculate_FeH()
        self.beginResetModel()
        self.spectral_model = spectral_model
        # Sort table by Z
        if spectral_model is not None:
            # First rows in table are fit elems
            # Other rows are rt_abundances
            self.num_fit_elems = len(spectral_model.elements)

            #elems = [k.decode() for k in spectral_model.metadata["rt_abundances"].keys()]
            elems = list(spectral_model.metadata["rt_abundances"].keys())
            Zs = [utils.element_to_atomic_number(elem) for elem in elems]
            sorted_indices = np.argsort(Zs)
            # Put in rt_abundances indices
            self.elem_order = dict(zip(self.num_fit_elems + np.arange(len(elems)), \
                                       np.array(elems)[sorted_indices]))
            # Put in parameters indices and extra_abundances
            for elem in self.extra_abundances:
                self.extra_abundances[elem] = [None, None]
            for i,elem in enumerate(spectral_model.elements):
                self.elem_order[i] = elem
                self.extra_abundances[elem] = [None, None]
        else:
            self.num_fit_elems = 0
            self.elem_order = None
        self.endResetModel()
        return None
    
    def rowCount(self, parent):
        if self.spectral_model is None:
            return 0
        try:
            return self.num_fit_elems + \
                   len(self.spectral_model.metadata["rt_abundances"])
        except (KeyError, TypeError):
            return 0
        
    def columnCount(self, parent):
        return 5
    
    def data(self, index, role):
        if role==QtCore.Qt.FontRole:
            return _QFONT
        if not index.isValid() or role != QtCore.Qt.DisplayRole:
            return None
        if self.spectral_model is None: return None
        elem = self.elem_order[index.row()]
        if index.column()==0: 
            return elem

        if elem in self.spectral_model.metadata["rt_abundances"]:
            logeps = self.spectral_model.metadata["rt_abundances"][elem]
        elif "fitted_result" not in self.spectral_model.metadata:
            logeps = np.nan
        else:
            fitted_result = self.spectral_model.metadata["fitted_result"]
            key = f"log_eps({elem})"
            assert key in fitted_result[0], f"{key} {fitted_result[0]}"
            logeps = fitted_result[0][key]
        
        if index.column()==1:
            return f"{logeps:.3f}"
        elif index.column()==2:
            return f"{logeps - solar_composition(elem) - self.parent.FeH:.3f}"
        elif (index.column()==3) or (index.column()==4):
            if (elem not in self.extra_abundances) or (self.extra_abundances[elem][index.column()-3] is None): return ""
            return f"{self.extra_abundances[elem][index.column() - 3]:.3f}"
        return None
    
    def headerData(self, col, orientation, role):
        if orientation == QtCore.Qt.Horizontal \
        and role == QtCore.Qt.DisplayRole:
            if col==0: return "El."
            if col==1: return "A(X)"
            if col==2: return "[X/Fe]"
            if col==3: return "\u03B4A(X)1"
            if col==4: return "\u03B4A(X)2"
        if role==QtCore.Qt.FontRole:
            return _QFONT
        return None
    
    def setData(self, index, value, role):
        # [X/Fe] and logeps appear to automatically update each other!
        if index.column()==0: return False
        if self.spectral_model is None: return False
        # Modify the spectral model abundance
        elem = self.elem_order[index.row()]
        if (index.column() == 3) or (index.column() == 4):
            if elem not in self.extra_abundances:
                self.extra_abundances[elem] = [None, None]
            if value == "":
                self.extra_abundances[elem][index.column()-3] = None
                self.dataChanged.emit(index, index, [QtCore.Qt.DisplayRole])
                return True
            try:
                value = float(value)
            except:
                return False
            else:
                self.extra_abundances[elem][index.column()-3] = value
                self.dataChanged.emit(index, index, [QtCore.Qt.DisplayRole])
                return True
        if elem in self.spectral_model.metadata["rt_abundances"]:
            try:
                value = float(value)
            except ValueError:
                return False
            else:
                if index.column() == 1:
                    self.spectral_model.metadata["rt_abundances"][elem] = value
                elif index.column() == 2:
                    self.spectral_model.metadata["rt_abundances"][elem] = \
                        value + solar_composition(elem) + self.parent.FeH
                return True
        elif elem in self.spectral_model.elements:
            try:
                value = float(value)
            except ValueError:
                return False

            # HACK
            # Replace abundance in both fitted parameters and abundances
            # SpectralSynthesisModel.__call__ uses fitted parameters to synth
            try:
                fitted_result = self.spectral_model.metadata["fitted_result"]
            except KeyError:
                logger.info("Run at least one fit before setting abundances!")
                return False
            else:
                key = f"log_eps({elem})"
                if index.column() == 1:
                    pass #value = value
                elif index.column() == 2:
                    value = value + solar_composition(elem) + self.parent.FeH

                fitted_result[0][key] = value
                for i,_elem in enumerate(self.spectral_model.elements):
                    if _elem == elem: break
                else: raise ValueError(elem+" "+str(self.spectral_model.elements))
                fitted_result[2]["abundances"][i] = value
                return True
        else:
            raise ValueError(elem+" "+str(self.spectral_model.elements))
                
    def flags(self, index):
        if not index.isValid():
            return None
        flags = QtCore.Qt.ItemIsEnabled|\
                QtCore.Qt.ItemIsSelectable
        if index.column()==1 or index.column(): #abundance
            flags |= QtCore.Qt.ItemIsEditable
        return flags

    def get_extra_abundances(self):
        """
        Returns None if no extra abundances, otherwise two dictionaries of the extra abundances
        """
        if self.elem_order is None: return None
        extra_abundances_1 = {}
        extra_abundances_2 = {}
        for elem in self.elem_order.values():
            if elem not in self.extra_abundances:
                self.extra_abundances[elem] = [None, None]
                continue
            if self.extra_abundances[elem][0] is not None:
                extra_abundances_1[elem] = self.extra_abundances[elem][0]
            if self.extra_abundances[elem][1] is not None:
                extra_abundances_2[elem] = self.extra_abundances[elem][1]
        if (extra_abundances_1 == {}) and (extra_abundances_2 == {}):
            return None
        return extra_abundances_1, extra_abundances_2
