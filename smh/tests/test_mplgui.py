#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import (division, print_function, absolute_import,
                        unicode_literals)

import logging
import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtWidgets
import sys, os

import matplotlib

from smh.gui import mpl
from smh.gui.base import SMHSpecDisplay
from smh.gui.base import MeasurementTableView, MeasurementTableModelBase, MeasurementTableModelProxy
from smh import Session
import numpy as np
from smh import utils
from smh.gui import style_utils

datadir = os.path.dirname(os.path.abspath(__file__))+'/test_data'

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)

def create_blank_window(width=800, height=400):
    window = QtWidgets.QMainWindow()
    window.resize(width, height)
    cw = QtWidgets.QWidget(window)
    window.setCentralWidget(cw)
    return window, cw

def test_MPLWidget():
    window, cw = create_blank_window()
    fig = mpl.MPLWidget(None, toolbar=False, autofocus=True)
    ax = fig.figure.add_subplot(1,1,1)
    ax.plot([1,2,3],[1,0,1],'k')
    label = QtWidgets.QLabel("Test")

    vbox = QtWidgets.QVBoxLayout(cw)
    vbox.addWidget(fig)
    vbox.addWidget(label)
    assert window is not None
    window.close()

def test_relim_axes_empty_collection():
    fig = mpl.MPLWidget(None, toolbar=False, autofocus=True)
    ax = fig.figure.add_subplot(1, 1, 1)
    xlim, ylim = style_utils.relim_axes(ax)
    assert xlim is None
    assert ylim is None

def test_fit_line_constant_x_with_uncertainty():
    m, b, ymean, yerr, m_stderr, n = utils.fit_line(
        np.array([1.0, 1.0]),
        np.array([2.0, 3.0]),
        np.array([0.1, 0.2]),
    )
    assert m == 0.0
    assert np.isfinite(b)
    assert np.isfinite(ymean)
    assert np.isfinite(yerr)
    assert np.isfinite(m_stderr)
    assert n == 2

def test_SMHSpecDisplay():
    session = Session.load(datadir+"/test_G64-12_v02.smh")
    window, cw = create_blank_window()
    
    vbox = QtWidgets.QVBoxLayout(cw)
    
    def get_selected_model():
        return session.spectral_models[0]
    fig = SMHSpecDisplay(None, session,
                         enable_masks=True,
                         get_selected_model=get_selected_model)
    
    
    vbox.addWidget(fig)
    vbox.setSpacing(0)
    #vbox.setContentsMargins(0,0,0,0)

    models = session.metadata["spectral_models"]
    model = models[0]
    model.fit()
    fig.set_selected_model(model)
    fig.update_spectrum_figure()
    assert window is not None
    window.close()

def test_SMHSpecDisplay_new_session():
    window, cw = create_blank_window()
    vbox = QtWidgets.QVBoxLayout(cw)
    fig = SMHSpecDisplay(None, None,
                         enable_masks=True)
    vbox.addWidget(fig)
    vbox.setSpacing(0)
    #vbox.setContentsMargins(0,0,0,0)

    session = Session.load(datadir+"/test_G64-12_v02.smh")
    m = session.metadata["spectral_models"].pop(0)
    fig.new_session(session)
    def get_selected_model():
        return session.spectral_models[0]
    # A bit of a hack
    fig.get_selected_model = get_selected_model

    models = session.metadata["spectral_models"]
    model = models[0]
    model.fit()
    fig.set_selected_model(model)
    fig.update_spectrum_figure()
    assert window is not None
    window.close()

def test_MeasurementTableView():
    session = Session.load(datadir+"/test_G64-12_v02.smh")
    session.measure_abundances()
    window, cw = create_blank_window()
    vbox = QtWidgets.QVBoxLayout(cw)

    columns = ["is_acceptable","wavelength", "expot", "species", "loggf", "elements",
               "equivalent_width","equivalent_width_uncertainty",
               "reduced_equivalent_width",
               "abundances","abundances_to_solar","abundance_uncertainties",
               "is_upper_limit","user_flag"]
    measurement_table = MeasurementTableModelBase(None, session, columns)
    view = MeasurementTableView(None, session)
    view.setModel(measurement_table)

    vbox.addWidget(view)
    assert window is not None
    window.close()

#### The proxy model is super slow if you emit dataChanged.
#### You can avoid this by explicitly connecting the view to update it.
#### It also causes segfaults for no apparent reason...so I'm commenting it out
#def test_MeasurementTableView_Sortable():
#    session = Session.load(datadir+"/test_G64-12_v02.smh")
#    session.measure_abundances()
#    window, cw = create_blank_window()
#    vbox = QtWidgets.QVBoxLayout(cw)
#
#    columns = ["is_acceptable","wavelength", "expot", "species", "loggf", "elements",
#               "equivalent_width","equivalent_width_uncertainty",
#               "reduced_equivalent_width",
#               "abundances","abundances_to_solar","abundance_uncertainties",
#               "is_upper_limit","user_flag"]
#    measurement_table = MeasurementTableModelBase(None, session, columns)
#    sort_and_filter = MeasurementTableModelProxy(None)
#    sort_and_filter.setSourceModel(measurement_table)
#    sort_and_filter.add_filter_function("test", lambda x: x.wavelength > 5000)
#    
#    view = MeasurementTableView(None)
#    view.setModel(sort_and_filter)
#    sort_and_filter.add_view_to_update(view)
#
#    vbox.addWidget(view)
#    return window

if __name__=="__main__":
    #w1 = test_MPLWidget()
    #w2 = test_SMHSpecDisplay()
    #w2b = test_SMHSpecDisplay_new_session()
    w3 = test_MeasurementTableView()
    w4 = test_MeasurementTableView_Sortable()

    #ws = [w1,w2,w2b,w3]
    ws = [w3, w4]

    for w in ws:
        w.show()
        w.raise_()
    sys.exit(app.exec())
