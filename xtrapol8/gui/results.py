"""Results viewer for Xtrapol8 PNG images and Matplotlib plots."""

import io
import pickle
import re
import shutil
from pathlib import Path

from PyQt5.QtCore import Qt, QTimer, QProcess, QSize
from PyQt5.QtGui import QPixmap
from PyQt5.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton,
                             QComboBox, QScrollArea, QFileDialog, QTabWidget, QMessageBox, QSizePolicy)
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT

from .plotting import Xtrapol8Plotter


MAIN_RESULTS = ["Riso_CCiso.pickle", "q_estimation.pickle", "k_estimation.pickle",
                "summed_difference_peaks.png"]

MAP_TYPES = ["Fextr", "qFextr", "kFextr", "Fgenick", "qFgenick", "kFgenick",
             "Fextr_calc", "qFextr_calc", "kFextr_calc"]


class _DataOnlyUnpickler(pickle.Unpickler):
    """Reject arbitrary Python objects in the occupancy recap."""

    def find_class(self, module, name):
        raise pickle.UnpicklingError("Python objects are not allowed in occupancy recap")


def _read_best_occupancies(path):
    if not path.is_file() or path.stat().st_size > 1_000_000:
        return {}, {}

    try:
        result = _DataOnlyUnpickler(io.BytesIO(path.read_bytes())).load()
        if not isinstance(result, dict):
            return {}, {}

        best, scripts = {}, {}
        for kind, entry in result.items():
            if not isinstance(kind, str) or not isinstance(entry, (list, tuple)) or not entry:
                continue

            value = float(entry[0])
            if 0 < value <= 1:
                key = kind.lower()
                best[key] = value

                if len(entry) > 1 and isinstance(entry[1], (str, bytes)):
                    script = entry[1].decode("utf-8", "replace") if isinstance(entry[1], bytes) else entry[1]
                    if script.endswith(".py"):
                        scripts[key] = script

        return best, scripts

    except (OSError, ValueError, TypeError, pickle.UnpicklingError, OverflowError):
        return {}, {}


def _group_occupancy(name):
    match = re.search(r"occupancy[_-]([0-9]+(?:\.[0-9]+)?)", name, re.I)
    return float(match.group(1)) if match else None


def _group_fextr(name):
    """Determine the extrapolation type from the occupancy folder name."""
    folder = Path(name).name.lower()

    if re.fullmatch(r"qweight_occupancy_\d+(?:\.\d+)?", folder):
        return "qfextr"
    if re.fullmatch(r"kweight_occupancy_\d+(?:\.\d+)?", folder):
        return "kfextr"
    if re.fullmatch(r"occupancy_\d+(?:\.\d+)?", folder):
        return "fextr"

    return None


def _file_signature(path):
    """Return file metadata used to detect changes during refresh."""
    try:
        stat = path.stat()
        return str(path.resolve()), stat.st_mtime_ns, stat.st_size
    except OSError:
        return str(path), None, None


class ImageWidget(QWidget):
    """Display a PNG image scaled to the available width."""

    def __init__(self, path, parent=None):
        super().__init__(parent)
        self.path = Path(path)
        self.pixmap = QPixmap(str(self.path))

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self.label = QLabel()
        self.label.setAlignment(Qt.AlignCenter)
        if self.pixmap.isNull():
            self.label.setText("Cannot read image")

        layout.addWidget(self.label)
        self._resize_image()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._resize_image()

    def _resize_image(self):
        if self.pixmap.isNull():
            return

        width = min(max(100, self.width() - 24), self.pixmap.width())
        self.label.setPixmap(self.pixmap.scaledToWidth(width, Qt.SmoothTransformation))


class FigureWidget(QWidget):
    """Display a Matplotlib figure with its standard navigation toolbar."""

    def __init__(self, figure, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)

        self.canvas = FigureCanvasQTAgg(figure)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.canvas.setMinimumHeight(380)

        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.toolbar.setIconSize(QSize(16, 16))
        self.toolbar.setMaximumHeight(28)
        self.toolbar.setMovable(False)
        self.toolbar.setFloatable(False)

        layout.addWidget(self.toolbar)
        layout.addWidget(self.canvas, 1)
        self.canvas.draw()


class ResultsGallery(QWidget):
    """Display Xtrapol8 result images and Matplotlib figures."""

    def __init__(self, parent=None):
        super().__init__(parent)

        self.root = QVBoxLayout(self)
        self.root.setContentsMargins(0, 0, 0, 0)
        self.root.setSpacing(4)

        self.note = QLabel("No results found yet.")
        self.root.addWidget(self.note)

        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.root.addWidget(self.scroll, 1)

        self.container = QWidget()
        self.items_layout = QVBoxLayout(self.container)
        self.items_layout.setContentsMargins(4, 4, 4, 4)
        self.items_layout.setSpacing(30)
        self.items_layout.setAlignment(Qt.AlignTop)

        self.scroll.setWidget(self.container)

        self._signature = None
        self._widgets = {}
        self._ordered_keys = []

    def has_item(self, key):
        """Return whether an item with this key is already displayed."""
        return key in self._widgets

    def set_items(self, items, signature=None):
        """Update displayed items while preserving existing widgets."""

        if signature is not None and signature == self._signature:
            return

        ordered_widgets = []
        ordered_keys = []

        for index, item in enumerate(items):
            if len(item) == 3:
                kind, content, title = item
                key = (kind, title, index)
            else:
                kind, content, title, key = item

            if key in self._widgets:
                item_widget = self._widgets[key]

            else:
                item_widget = QWidget(self.container)
                item_layout = QVBoxLayout(item_widget)
                item_layout.setContentsMargins(0, 0, 0, 0)
                item_layout.setSpacing(3)

                heading = QLabel(title)
                heading.setTextInteractionFlags(Qt.TextSelectableByMouse)
                item_layout.addWidget(heading)

                if kind == "image":
                    item_layout.addWidget(ImageWidget(content))

                elif kind == "figure":
                    item_layout.addWidget(FigureWidget(content))

                self._widgets[key] = item_widget

            ordered_widgets.append(item_widget)
            ordered_keys.append(key)

        if ordered_keys != self._ordered_keys:
            while self.items_layout.count():
                self.items_layout.takeAt(0)

            for item_widget in ordered_widgets:
                self.items_layout.addWidget(item_widget)

            self._ordered_keys = ordered_keys

        current_keys = set(ordered_keys)

        for key in list(self._widgets):
            if key not in current_keys:
                widget = self._widgets.pop(key)
                widget.deleteLater()

        if items:
            self.note.setText(
                "{} result{}".format(
                    len(items),
                    "" if len(items) == 1 else "s"
                )
            )
        else:
            self.note.setText("No results found yet.")

        self._signature = signature

class _MethodPage(QWidget):
    """Independent occupancy selection, gallery and Coot action."""

    def __init__(self, viewer, kind):
        super().__init__()
        self.viewer = viewer
        self.kind = kind
        self.folders = {}

        layout = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(QLabel("Occupancy:"))

        self.selector = QComboBox()
        self.selector.setMinimumWidth(110)
        self.selector.setMaximumWidth(190)
        self.selector.currentIndexChanged.connect(self.show_occupation)
        row.addWidget(self.selector)

        self.best_label = QLabel("Best occupancy / α: —")
        row.addWidget(self.best_label)

        self.best_button = QPushButton("Go to best")
        self.best_button.clicked.connect(self.go_to_best)
        row.addWidget(self.best_button)

        self.coot_button = QPushButton("Open in Coot")
        self.coot_button.setToolTip("Available only at the optimal occupancy with an existing Coot script")
        self.coot_button.clicked.connect(self.open_coot)
        row.addWidget(self.coot_button)

        row.addStretch(1)
        layout.addLayout(row)

        self.gallery = ResultsGallery()
        layout.addWidget(self.gallery, 1)
        self.show_occupation()

    def update_folders(self, folders):
        previous = self.selector.currentText()
        self.folders = folders
        names = sorted(folders, key=lambda name: (_group_occupancy(name) or 0, name))

        current_names = [self.selector.itemText(i) for i in range(self.selector.count())]
        if current_names != names:
            self.selector.blockSignals(True)
            self.selector.clear()
            self.selector.addItems(names)
            index = self.selector.findText(previous)
            self.selector.setCurrentIndex(index if index >= 0 else (0 if names else -1))
            self.selector.blockSignals(False)

        self.show_occupation()

    def best(self):
        return self.viewer._best.get(self.kind)

    def script(self):
        raw = self.viewer._scripts.get(self.kind)
        if not raw or self.viewer.directory is None:
            return None

        path = Path(raw).expanduser()
        if not path.is_absolute():
            path = self.viewer.directory / path
        return path.resolve()

    def show_occupation(self, *_):
        folder = self.folders.get(self.selector.currentText())
        descriptors = self.viewer._occupancy_descriptors(folder, self.kind) if folder is not None else []
        self.viewer._display_items(self.gallery, descriptors)

        best = self.best()
        self.best_label.setText(
            f"Best occupancy: {best:.3f}  |  α: {1 / best:.2f}"
            if best is not None and best > 0 else "Best occupancy / α: —"
        )

        available = best is not None and any(
            _group_occupancy(name) is not None and abs(_group_occupancy(name) - best) < 0.00051
            for name in self.folders
        )
        self.best_button.setEnabled(available)

        selected = _group_occupancy(self.selector.currentText())
        script = self.script()
        self.coot_button.setEnabled(
            available and selected is not None and abs(selected - best) < 0.00051
            and script is not None and script.is_file()
        )

    def go_to_best(self):
        best = self.best()
        if best is None:
            return

        for index in range(self.selector.count()):
            occupancy = _group_occupancy(self.selector.itemText(index))
            if occupancy is not None and abs(occupancy - best) < 0.00051:
                self.selector.setCurrentIndex(index)
                return

    def open_coot(self):
        if self.coot_button.isEnabled():
            self.viewer._launch_coot(self.script())


class ResultsViewer(QWidget):
    """Per-run Xtrapol8 results viewer."""

    METHODS = (("fextr", "Fextr"), ("qfextr", "qFextr"), ("kfextr", "kFextr"))

    def __init__(self, directory=None, parent=None):
        super().__init__(parent)
        self.directory = Path(directory).expanduser().resolve() if directory else None
        self.plotter = Xtrapol8Plotter()
        self._best, self._scripts, self._groups = {}, {}, {}

        layout = QVBoxLayout(self)
        top = QHBoxLayout()

        self.location = QLabel()
        self.location.setTextInteractionFlags(Qt.TextSelectableByMouse)
        top.addWidget(self.location, 1)

        choose = QPushButton("Open results folder…")
        choose.clicked.connect(self.choose_directory)
        top.addWidget(choose)

        refresh = QPushButton("Refresh")
        refresh.clicked.connect(self.refresh)
        top.addWidget(refresh)

        self.main_map_type_label = QLabel("Map type:")
        top.addWidget(self.main_map_type_label)

        self.main_map_type = QComboBox()
        self.main_map_type.currentTextChanged.connect(self.refresh_main_results)
        top.addWidget(self.main_map_type)

        self.main_map_type_label.setVisible(False)
        self.main_map_type.setVisible(False)

        self.open_fofo_button = QPushButton("Open FoFo map in Coot")
        self.open_fofo_button.clicked.connect(self.open_fofo_coot)
        self.open_fofo_button.setVisible(False)
        top.addWidget(self.open_fofo_button)
        layout.addLayout(top)

        self.main = ResultsGallery()
        layout.addWidget(self.main, 1)

        # The occupancy page is exposed separately for the parent GUI.
        self.occupancies_page = QWidget()
        occ_layout = QVBoxLayout(self.occupancies_page)
        actions = QHBoxLayout()

        choose_occ = QPushButton("Open results folder…")
        choose_occ.clicked.connect(self.choose_directory)
        actions.addWidget(choose_occ)

        refresh_occ = QPushButton("Refresh")
        refresh_occ.clicked.connect(self.refresh)
        actions.addWidget(refresh_occ)
        actions.addStretch(1)
        occ_layout.addLayout(actions)

        self.method_tabs = QTabWidget()
        occ_layout.addWidget(self.method_tabs, 1)
        self.pages = {kind: _MethodPage(self, kind) for kind, _ in self.METHODS}

        self.timer = QTimer(self)
        self.timer.setInterval(10000)
        self.timer.timeout.connect(self.refresh)
        self.timer.start()
        self.refresh()

    @property
    def current_page(self):
        return self.method_tabs.currentWidget()

    @property
    def selector(self):
        return self.current_page.selector if self.current_page is not None else None

    @property
    def coot_button(self):
        return self.current_page.coot_button if self.current_page is not None else None

    def _script_for_current(self):
        return self.current_page.script() if self.current_page is not None else None

    def _best_for_current(self):
        return self.current_page.best() if self.current_page is not None else None

    def go_to_best(self):
        if self.current_page is not None:
            self.current_page.go_to_best()

    def open_coot(self):
        if self.current_page is not None:
            self.current_page.open_coot()

    def open_fofo_coot(self):
        self._launch_coot(self._fofo_coot_script())

    def _fofo_coot_script(self):
        if self.directory is None:
            return None

        for name in ("coot_all_qFo-Fo.py", "coot_all_kFo-Fo.py", "coot_all_Fo-Fo.py"):
            path = self.directory / name
            if path.is_file():
                return path.resolve()
        return None

    def choose_directory(self):
        path = QFileDialog.getExistingDirectory(
            self, "Select Xtrapol8 results directory", str(self.directory or Path.home())
        )
        if path:
            self.directory = Path(path).resolve()
            self.refresh()

    def _make_plot_item(self, path, plot_type, map_type=None):
        """Create a Matplotlib figure from an Xtrapol8 plot pickle."""
        try:
            if plot_type == "main":
                figure = self.plotter.create_main_plot(path, map_type)
            else:
                figure = self.plotter.create_occupancy_plot(path)

            return ("figure", figure, path.name) if figure is not None else None

        except Exception as exc:
            # Results can be incomplete while Xtrapol8 is still running.
            print(f"Could not create plot from {path}: {exc}")
            return None

    def _display_items(self, gallery, descriptors):
        """Convert image and plot descriptors into gallery items."""
        signature = tuple(
            (kind, _file_signature(path), title, *descriptor[3:])
            for descriptor in descriptors
            for kind, path, title in [descriptor[:3]]
        )

        if signature == gallery._signature:
            return

        items = []
        failed = False

        for descriptor in descriptors:
            kind, path, title = descriptor[:3]

            if kind == "image":
                items.append(("image", path, title))
            elif kind == "plot":
                item = self._make_plot_item(path, descriptor[3], descriptor[4])
                if item is not None:
                    items.append(item)
                else:
                    failed = True

        gallery.set_items(items, signature if not failed else None)

    def _main_descriptors(self):
        """Build the Main results in the original Xtrapol8 order."""
        if self.directory is None or not self.directory.is_dir():
            return []

        descriptors = []

        def add_image(name):
            path = self.directory / name
            if path.is_file():
                descriptors.append(("image", path, name))

        def add_plot(name, map_type=None):
            path = self.directory / name
            if path.is_file():
                descriptors.append(("plot", path, name, "main", map_type))

        for filename in MAIN_RESULTS[:3]:
            add_plot(filename)

        add_image("summed_difference_peaks.png")

        # Display FoFo results first.
        add_plot("Fextr_binstats.pickle")

        # Display additional results for the selected map type.
        map_type = self.main_map_type.currentText()

        if map_type:
            add_plot("Fextr_binstats.pickle", map_type)
            add_plot("Fextr_negative.pickle", map_type)
            add_plot(f"alpha_occupancy_determination_{map_type}.pickle", map_type)
            add_plot(f"{map_type}_refinement_R-factors_per_alpha.pickle", map_type)
            add_image(f"Distance_difference_plot_{map_type}.png")

        return descriptors

    def refresh_main_results(self):
        self._update_map_type_options()
        self._display_items(self.main, self._main_descriptors())
        
    def _update_map_type_options(self):
        """Show only map types for which results are available."""
        if self.directory is None or not self.directory.is_dir():
            available = []
        else:
            available = []

            for map_type in MAP_TYPES:
                expected_files = (
                    f"alpha_occupancy_determination_{map_type}.pickle",
                    f"{map_type}_refinement_R-factors_per_alpha.pickle",
                    f"Distance_difference_plot_{map_type}.png",
                )

                if any((self.directory / name).is_file() for name in expected_files):
                    available.append(map_type)

        current = self.main_map_type.currentText()
        existing = [
            self.main_map_type.itemText(i)
            for i in range(self.main_map_type.count())
        ]

        if existing != available:
            self.main_map_type.blockSignals(True)
            self.main_map_type.clear()
            self.main_map_type.addItems(available)

            if current in available:
                self.main_map_type.setCurrentText(current)
            elif available:
                self.main_map_type.setCurrentIndex(0)
            else:
                self.main_map_type.setCurrentIndex(-1)

            self.main_map_type.blockSignals(False)

        visible = bool(available)
        self.main_map_type_label.setVisible(visible)
        self.main_map_type.setVisible(visible)

    def _find_file(self, folder, filename):
        """Find a named result in an occupancy folder."""
        path = folder / filename
        if path.is_file():
            return path

        matches = list(folder.rglob(filename))
        return matches[0] if matches else None

    def _occupancy_descriptors(self, folder, kind):
        """Build the ordered plots for one selected occupancy folder."""
        if folder is None:
            return []

        map_type = {"fextr": "Fextr", "qfextr": "qFextr", "kfextr": "kFextr"}[kind]
        descriptors = []

        for filename in (f"{map_type}_negative_reflections.pickle", f"{map_type}_FsigF.pickle"):
            path = self._find_file(folder, filename)
            if path is not None:
                descriptors.append(("plot", path, filename, "occupancy", None))

        # Prefer the Matplotlib DDM pickle, retaining the legacy PNG fallback.
        ddm_files = sorted(folder.rglob("ddm_*.pickle"))
        if ddm_files:
            path = ddm_files[0]
            descriptors.append(("plot", path, path.name, "occupancy", None))
        else:
            png_files = sorted(folder.rglob("Distance_difference_plot*.png"))
            if png_files:
                path = png_files[0]
                descriptors.append(("image", path, path.name))

        return descriptors

    def refresh(self):
        self.location.setText(f"Results: {self.directory}" if self.directory else "Select a results directory")
        groups = {kind: {} for kind, _ in self.METHODS}
        self._best, self._scripts = {}, {}

        if self.directory and self.directory.is_dir():
            # Include occupancy folders whose results have not yet been written.
            for folder in self.directory.iterdir():
                if folder.is_dir():
                    kind = _group_fextr(folder.name)
                    if kind:
                        groups[kind][folder.name] = folder

            self._best, self._scripts = _read_best_occupancies(self.directory / "occupancy_recap.pickle")

        self.open_fofo_button.setVisible(self._fofo_coot_script() is not None)
        self._groups = groups
        self.refresh_main_results()

        active = self.current_page.kind if self.current_page is not None else None
        available = [kind for kind, _ in self.METHODS if groups[kind]]
        current = [self.method_tabs.widget(i) for i in range(self.method_tabs.count())]
        expected = [self.pages[kind] for kind in available]

        if current != expected:
            self.method_tabs.clear()
            for kind, label in self.METHODS:
                if kind in available:
                    self.method_tabs.addTab(self.pages[kind], label)

            if active in available:
                self.method_tabs.setCurrentWidget(self.pages[active])

        for kind, page in self.pages.items():
            page.update_folders(groups[kind])

    def _launch_coot(self, script):
        if script is None or not script.is_file():
            QMessageBox.warning(self, "Coot", "The Coot script is unavailable.")
            return

        executable = shutil.which("coot-1")
        if not executable:
            QMessageBox.warning(
                self, "Coot-1 not found",
                "Could not find coot-1 on PATH. Launch the Qt GUI from a shell where coot-1 is available."
            )
            return

        started, _pid = QProcess.startDetached(
            executable, ["--no-state-script", "--script", str(script)], str(self.directory)
        )
        if not started:
            QMessageBox.warning(self, "Coot", f"Failed to launch {executable}")
