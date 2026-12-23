"""Dark precision optical/CAD studio stylesheet for PySide6.

Design tokens:
- Sharp architectural radii (1-2px) for a technical CAD feel
- Transparent label/control containers (no black highlight boxes behind text)
- High-contrast sidebar typography (#f1f5f9 primary, #b8c7dc secondary)
- Distinct emerald progress bar (#10b981) vs. sky-blue Generate button (#0ea5e9)
"""

DARK_STYLESHEET = """
QMainWindow, QDialog {
    background-color: #0e1118;
    color: #f1f5f9;
    font-family: "Segoe UI", "Inter", system-ui, sans-serif;
    font-size: 12px;
}

QWidget#centralWidget, QWidget#rightPanel {
    background-color: #0e1118;
    color: #f1f5f9;
}

QWidget#sliderRow, QWidget#optBody, QWidget#subPage {
    background-color: transparent;
}

QLabel {
    background-color: transparent;
    color: #e6edf7;
}

QToolTip {
    background-color: #161d2b;
    color: #f8fafc;
    border: 1px solid #38bdf8;
    border-radius: 2px;
    padding: 6px 8px;
    font-size: 11px;
}

QMenuBar {
    background-color: #131722;
    color: #e2e8f0;
    border-bottom: 1px solid #252e42;
    padding: 2px 6px;
}
QMenuBar::item {
    background: transparent;
    padding: 5px 10px;
    border-radius: 2px;
}
QMenuBar::item:selected {
    background-color: #243047;
}
QMenu {
    background-color: #161b26;
    color: #e2e8f0;
    border: 1px solid #2d3850;
    padding: 3px;
}
QMenu::item {
    padding: 6px 22px 6px 12px;
    border-radius: 2px;
}
QMenu::item:selected {
    background-color: #0284c7;
    color: #ffffff;
}
QMenu::item:disabled {
    color: #5b6982;
}

QScrollArea {
    border: none;
    background-color: #131722;
}
QScrollBar:vertical {
    background: #131722;
    width: 8px;
    margin: 0;
}
QScrollBar::handle:vertical {
    background: #33405a;
    min-height: 24px;
    border-radius: 1px;
}
QScrollBar::handle:vertical:hover {
    background: #485a7d;
}
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {
    height: 0;
}

QFrame#sidebar {
    background-color: #131722;
    border-right: 1px solid #252e42;
}

QWidget#sidebarContent {
    background-color: #131722;
}

QFrame#sidebarFooter {
    background-color: #111520;
    border-top: 1px solid #252e42;
}

QFrame#card {
    background-color: #1a202e;
    border: 1px solid #2c374e;
    border-radius: 2px;
}

QFrame#viewportToolbar {
    background-color: #131722;
    border-bottom: 1px solid #252e42;
}

QFrame#statusBarFrame {
    background-color: #11151f;
    border-top: 1px solid #252e42;
}

QLabel#appTitle {
    font-size: 15px;
    font-weight: 700;
    color: #f8fafc;
    letter-spacing: 0.2px;
}

QLabel#appSubtitle {
    font-size: 11px;
    color: #9fb0c8;
}

QLabel#sectionTitle {
    font-size: 11px;
    font-weight: 700;
    color: #7dd3fc;
    letter-spacing: 0.6px;
}

QLabel#mutedLabel {
    color: #a8b7ce;
    font-size: 10px;
}

QLabel#propLabel {
    color: #f1f5f9;
    font-size: 11px;
    font-weight: 500;
}

QLabel#optLabel {
    color: #e6edf7;
    font-size: 11px;
}

QLabel#previewBox {
    background-color: #0b0e14;
    border: 1px solid #2d3850;
    border-radius: 2px;
    color: #9fb0c8;
}

QLabel#readOnlyBadge {
    background-color: #1d2638;
    border: 1px solid #32415e;
    border-radius: 2px;
    padding: 4px 8px;
    color: #cbd5e1;
    font-size: 11px;
    font-weight: 600;
}

QLabel#statsLabel {
    color: #b8c7dc;
    font-family: "Consolas", "Cascadia Mono", monospace;
    font-size: 11px;
}

QLabel#hintLabel {
    color: #8ea0ba;
    font-size: 11px;
}

QLabel#stageLabel {
    color: #b8c7dc;
    font-size: 11px;
}

QPushButton {
    background-color: #232c3f;
    border: 1px solid #384663;
    border-radius: 2px;
    padding: 5px 10px;
    color: #f1f5f9;
    font-weight: 600;
}
QPushButton:hover {
    background-color: #2f3b54;
    border-color: #4f638a;
}
QPushButton:pressed {
    background-color: #1c2434;
}
QPushButton:disabled {
    color: #62708a;
    background-color: #171d29;
    border-color: #252e40;
}

QPushButton#primaryButton {
    background-color: #0ea5e9;
    border: 1px solid #38bdf8;
    border-radius: 2px;
    color: #06131f;
    font-weight: 700;
    padding: 8px 14px;
    font-size: 12px;
}
QPushButton#primaryButton:hover {
    background-color: #38bdf8;
}
QPushButton#primaryButton:disabled {
    background-color: #1e3a52;
    border-color: #264865;
    color: #7c9bb8;
}

QPushButton#segButton {
    background-color: #1d2434;
    border: 1px solid #323e57;
    border-radius: 2px;
    padding: 5px 10px;
    font-size: 11px;
    font-weight: 600;
    color: #c2cfe2;
}
QPushButton#segButton:hover {
    background-color: #283349;
    color: #f8fafc;
}
QPushButton#segButton:checked {
    background-color: #0c4a6e;
    border-color: #38bdf8;
    color: #e0f2fe;
}

QPushButton#toggleChip {
    background-color: #1c2332;
    border: 1px solid #323e57;
    border-radius: 2px;
    padding: 5px 9px;
    font-size: 11px;
    font-weight: 600;
    color: #bac8dc;
}
QPushButton#toggleChip:hover {
    background-color: #283349;
    color: #f8fafc;
}
QPushButton#toggleChip:checked {
    background-color: #1e3a5f;
    border-color: #38bdf8;
    color: #7dd3fc;
}

QPushButton#presetBtn {
    background-color: transparent;
    border: 1px solid #334059;
    border-radius: 2px;
    padding: 3px 7px;
    font-size: 11px;
    color: #cbd5e1;
}
QPushButton#presetBtn:hover {
    background-color: #253047;
    color: #ffffff;
}
QPushButton#presetBtn:disabled {
    color: #5b6982;
    border-color: #232b3b;
}

QSlider {
    background-color: transparent;
}
QSlider::groove:horizontal {
    background: #2c364d;
    height: 4px;
    border-radius: 1px;
}
QSlider::sub-page:horizontal {
    background: #38bdf8;
    height: 4px;
    border-radius: 1px;
}
QSlider::handle:horizontal {
    background: #f0f9ff;
    border: 1px solid #0284c7;
    width: 10px;
    height: 14px;
    margin: -5px 0;
    border-radius: 2px;
}
QSlider::handle:horizontal:hover {
    background: #ffffff;
    border-color: #38bdf8;
}

QComboBox, QDoubleSpinBox, QSpinBox {
    background-color: #111622;
    border: 1px solid #34415c;
    border-radius: 2px;
    padding: 3px 6px;
    color: #f1f5f9;
}
QComboBox:hover, QDoubleSpinBox:hover, QSpinBox:hover {
    border-color: #4f638a;
}
QComboBox:focus, QDoubleSpinBox:focus, QSpinBox:focus {
    border-color: #38bdf8;
}
QComboBox::drop-down {
    border: none;
    width: 18px;
}
QComboBox QAbstractItemView {
    background-color: #161c29;
    color: #f1f5f9;
    border: 1px solid #34415c;
    selection-background-color: #0c4a6e;
}

QDoubleSpinBox#inlinePropSpin {
    background-color: #111622;
    border: 1px solid #34415c;
    border-radius: 2px;
    padding: 1px 4px;
    color: #7dd3fc;
    font-family: "Consolas", "Cascadia Mono", monospace;
    font-size: 11px;
}
QDoubleSpinBox#inlinePropSpin:focus {
    border-color: #38bdf8;
    color: #f0f9ff;
}

QCheckBox {
    background-color: transparent;
    spacing: 7px;
    color: #f1f5f9;
    font-size: 11px;
}
QCheckBox::indicator {
    width: 14px;
    height: 14px;
    border-radius: 2px;
    border: 1px solid #485a7d;
    background-color: #111622;
}
QCheckBox::indicator:hover {
    border-color: #38bdf8;
}
QCheckBox::indicator:checked {
    background-color: #0ea5e9;
    border-color: #38bdf8;
}

QProgressBar {
    background-color: #0f141e;
    border: 1px solid #2b384e;
    border-radius: 1px;
    text-align: center;
}
QProgressBar::chunk {
    background-color: #10b981;
    border-radius: 0px;
}

QToolButton#collapsibleToggle {
    background: transparent;
    border: none;
    color: #7dd3fc;
    font-size: 11px;
    font-weight: 700;
    letter-spacing: 0.2px;
    text-align: left;
    padding: 2px 0;
}

QTabWidget::pane {
    background-color: #131722;
    border: 1px solid #2c374e;
    border-radius: 2px;
    top: -1px;
}

QTabBar::tab {
    background-color: #181e2c;
    color: #a8b7ce;
    border: 1px solid #2c374e;
    border-bottom: none;
    border-top-left-radius: 2px;
    border-top-right-radius: 2px;
    padding: 7px 14px;
    margin-right: 2px;
    font-size: 11px;
    font-weight: 600;
}
QTabBar::tab:hover {
    background-color: #212a3d;
    color: #f1f5f9;
}
QTabBar::tab:selected {
    background-color: #131722;
    color: #f8fafc;
    border-top: 2px solid #38bdf8;
    border-bottom: 1px solid #131722;
}
"""
