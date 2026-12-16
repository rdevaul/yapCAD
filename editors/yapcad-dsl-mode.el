;;; yapcad-dsl-mode.el --- Major mode for yapCAD DSL files -*- lexical-binding: t; -*-

;; Copyright (C) 2024 yapCAD Authors
;; Author: yapCAD Project
;; Version: 1.0.0
;; Keywords: languages, cad
;; URL: https://github.com/yapCAD/yapCAD
;; Package-Requires: ((emacs "25.1"))

;; This file is not part of GNU Emacs.

;;; Commentary:

;; Major mode for editing yapCAD DSL (.dsl) files.
;;
;; yapCAD DSL is a domain-specific language for parametric CAD design
;; with Python-like syntax, strong typing, and provenance tracking.
;;
;; Features:
;; - Syntax highlighting for keywords, types, operators, and literals
;; - Python-style indentation (4 spaces)
;; - Comment support (# for line comments)
;; - Automatic pairing of brackets and quotes
;;
;; Installation:
;;   Add to your init.el:
;;     (add-to-list 'load-path "/path/to/yapCAD/editors")
;;     (require 'yapcad-dsl-mode)
;;
;;   Or use use-package:
;;     (use-package yapcad-dsl-mode
;;       :load-path "/path/to/yapCAD/editors"
;;       :mode "\\.dsl\\'")

;;; Code:

(require 'rx)

(defgroup yapcad-dsl nil
  "Major mode for yapCAD DSL files."
  :group 'languages
  :prefix "yapcad-dsl-")

(defcustom yapcad-dsl-indent-offset 4
  "Indentation offset for yapCAD DSL."
  :type 'integer
  :group 'yapcad-dsl)

;;; Syntax Table

(defvar yapcad-dsl-mode-syntax-table
  (let ((table (make-syntax-table)))
    ;; Comments: # to end of line
    (modify-syntax-entry ?# "<" table)
    (modify-syntax-entry ?\n ">" table)

    ;; Strings
    (modify-syntax-entry ?\" "\"" table)

    ;; Operators and punctuation
    (modify-syntax-entry ?+ "." table)
    (modify-syntax-entry ?- "." table)
    (modify-syntax-entry ?* "." table)
    (modify-syntax-entry ?/ "." table)
    (modify-syntax-entry ?% "." table)
    (modify-syntax-entry ?< "." table)
    (modify-syntax-entry ?> "." table)
    (modify-syntax-entry ?= "." table)
    (modify-syntax-entry ?! "." table)

    ;; Underscore is part of identifiers
    (modify-syntax-entry ?_ "w" table)

    ;; Brackets
    (modify-syntax-entry ?\( "()" table)
    (modify-syntax-entry ?\) ")(" table)
    (modify-syntax-entry ?\[ "(]" table)
    (modify-syntax-entry ?\] ")[" table)
    (modify-syntax-entry ?\{ "(}" table)
    (modify-syntax-entry ?\} "){" table)

    table)
  "Syntax table for `yapcad-dsl-mode'.")

;;; Font Lock (Syntax Highlighting)

(defconst yapcad-dsl-keywords
  '(;; Core keywords
    "module" "use" "def" "command" "return" "emit"
    "if" "elif" "else" "for" "in" "while"
    "assert" "require" "pass" "as" "match" "export"
    "native" "let" "with" "fn" "exports" "python"
    ;; Logical operators
    "and" "or" "not"
    ;; Closure
    "close" "closeC0" "closeC1")
  "yapCAD DSL keywords.")

(defconst yapcad-dsl-types
  '(;; Primitive types
    "int" "float" "string" "str" "bool"
    ;; Point/vector types
    "point" "point2d" "point3d"
    "vector" "vector2d" "vector3d"
    "transform"
    ;; Curve types
    "line_segment" "arc" "circle" "ellipse"
    "parabola" "hyperbola" "catmullrom" "nurbs" "bezier"
    ;; Path types
    "path2d" "path3d" "profile2d" "region2d" "loop3d"
    ;; Surface/solid types
    "surface" "shell" "solid"
    ;; Handle types
    "edge" "assembly"
    ;; Generic types
    "list" "dict")
  "yapCAD DSL type names (from yapcad.dsl.types).")

(defconst yapcad-dsl-constants
  '("True" "False" "true" "false")
  "yapCAD DSL constants.")

(defconst yapcad-dsl-builtins
  ;; Every builtin the DSL interpreter can call, from the runtime registry
  ;; (yapcad.dsl.runtime.builtins.get_builtin_registry()), sorted.
  ;; Regenerate when builtins are added or removed.
  '("abs" "acos" "add_joint_coupling" "add_mate" "add_named_mate" "add_part"
    "all_true" "any_true" "append" "apply" "apply_point" "apply_surface"
    "apply_vector" "arc" "area" "asin" "assembly" "assembly_compound"
    "assembly_report" "atan" "atan2" "bezier" "box" "capsule" "catmullrom"
    "ceil" "centroid" "chamfer" "chamfer_edges" "circle" "close_path"
    "compound" "concat" "cone" "conic_tube" "cos" "curve_length" "cylinder"
    "degrees" "difference" "difference2d" "difference2d_all"
    "difference_all" "disk" "distance" "dodecahedron" "ellipse"
    "emit_assembly" "empty_solid" "engrave_text" "exp" "extrude"
    "extrude_field" "fillet" "fillet_edges" "fix_part" "flatten" "floor"
    "gyroid_lattice" "helical_extrude" "herringbone_gear"
    "identity_transform" "intersect_edges" "intersection" "intersection2d"
    "intersection2d_all" "intersection_all" "involute_gear" "is_empty" "len"
    "line" "linear_pattern" "loft" "log" "log10" "make_path2d" "make_path3d"
    "max" "max_of" "metric_hex_bolt" "metric_hex_nut" "min" "min_of"
    "mirror" "mirror_2d" "mirror_y" "miter_gear" "nurbs" "oblate_spheroid"
    "offset_solid" "part_transform" "path3d_arc" "path3d_arc_auto"
    "path3d_eval" "path3d_length" "path3d_line" "perimeter" "pi" "point"
    "point2d" "polygon" "pow" "print" "product" "radial_pattern" "radians"
    "range" "rectangle" "region_from_spline" "regular_polygon" "repeat_fill"
    "repeat_polar" "repeat_solid" "reverse" "revolve" "revolve_field"
    "rotate" "rotate_2d" "rotate_xform" "round" "sample_curve"
    "sample_curve_n" "scale" "scale_uniform" "scale_xform"
    "schwarz_p_lattice" "select_bottom_edges" "select_edges_at_z"
    "select_edges_by_direction" "select_edges_by_length"
    "select_edges_in_z_range" "select_horizontal_edges" "select_top_edges"
    "select_vertical_edges" "set_joint_position" "set_mate_limits"
    "shell_solid" "sin" "smooth_difference" "smooth_intersection"
    "smooth_union" "solve_assembly" "sphere" "spherical_shell" "split_solid"
    "sqrt" "str" "straight_bevel_gear" "subtract_edges" "sum"
    "sun_gear_with_hub" "surface_area" "sweep" "sweep_adaptive"
    "sweep_adaptive_frenet" "sweep_adaptive_hollow"
    "sweep_adaptive_hollow_frenet" "sweep_hollow" "tan" "tau"
    "text_on_surface" "text_solid" "text_solid_fitted" "text_width" "torus"
    "translate" "translate_xform" "tube" "twist_solid" "unified_hex_bolt"
    "unified_hex_nut" "union" "union2d" "union2d_all" "union_all"
    "union_edges" "validate_assembly" "vector" "vector2d" "vertex_centroid"
    "volume")
  "yapCAD DSL builtin functions.")

(defvar yapcad-dsl-font-lock-keywords
  `(
    ;; Comments (handled by syntax table, but ensure highlighting)
    (,(rx line-start (* space) "#" (* any)) . font-lock-comment-face)

    ;; Module declaration
    (,(rx word-start "module" word-end (+ space) (group (+ (any word ?_))))
     (1 font-lock-function-name-face))

    ;; Command/function definitions
    (,(rx word-start (or "def" "command") word-end (+ space)
          (group (+ (any word ?_))))
     (1 font-lock-function-name-face))

    ;; Keywords
    (,(regexp-opt yapcad-dsl-keywords 'words) . font-lock-keyword-face)

    ;; Types
    (,(regexp-opt yapcad-dsl-types 'words) . font-lock-type-face)

    ;; Constants (True/False)
    (,(regexp-opt yapcad-dsl-constants 'words) . font-lock-constant-face)

    ;; Builtins
    (,(regexp-opt yapcad-dsl-builtins 'words) . font-lock-builtin-face)

    ;; Decorators (@native, etc.)
    (,(rx "@" (+ (any word ?_))) . font-lock-preprocessor-face)

    ;; Type annotations (variable: type)
    (,(rx ":" (+ space) (group (+ (any word ?_ ?< ?> ?,))))
     (1 font-lock-type-face))

    ;; Return type (-> type)
    (,(rx "->" (+ space) (group (+ (any word ?_))))
     (1 font-lock-type-face))

    ;; Numeric literals
    (,(rx word-start
          (or
           ;; Hex
           (seq "0" (any "xX") (+ (any "0-9a-fA-F")))
           ;; Binary
           (seq "0" (any "bB") (+ (any "01")))
           ;; Float with exponent
           (seq (? (any "+-")) (+ digit) (? "." (* digit))
                (any "eE") (? (any "+-")) (+ digit))
           ;; Float with decimal
           (seq (? (any "+-")) (+ digit) "." (* digit))
           ;; Integer
           (seq (? (any "+-")) (+ digit)))
          word-end)
     . font-lock-constant-face)

    ;; String literals
    (,(rx "\"" (* (or (not (any "\"\\")) (seq "\\" any))) "\"")
     . font-lock-string-face)

    ;; Variable assignment (name = or name: type =)
    (,(rx word-start (group (+ (any word ?_))) (+ space)
          (? ":" (* (not (any "="))) "="))
     (1 font-lock-variable-name-face))

    ;; Parameter names in function definitions
    (,(rx "(" (* space) (group (+ (any word ?_))) (* space) ":")
     (1 font-lock-variable-name-face)))
  "Font lock keywords for `yapcad-dsl-mode'.")

;;; Indentation

(defun yapcad-dsl-indent-line ()
  "Indent current line as yapCAD DSL code."
  (interactive)
  (let ((indent (yapcad-dsl--calculate-indent)))
    (when indent
      (if (<= (current-column) (current-indentation))
          (indent-line-to indent)
        (save-excursion
          (indent-line-to indent))))))

(defun yapcad-dsl--calculate-indent ()
  "Calculate the indentation for the current line."
  (save-excursion
    (beginning-of-line)
    (if (bobp)
        0
      (let ((not-indented t)
            (cur-indent 0))
        ;; Check if we're at a dedent keyword
        (if (looking-at "^[ \t]*\\(else\\|elif\\)[ \t]*:")
            (progn
              (forward-line -1)
              (while (and (not (bobp))
                          (looking-at "^[ \t]*$"))
                (forward-line -1))
              (setq cur-indent (current-indentation)))
          ;; Normal indentation
          (forward-line -1)
          (while (and (not (bobp))
                      (looking-at "^[ \t]*$"))
            (forward-line -1))
          (setq cur-indent (current-indentation))
          ;; Check if previous line ends with colon
          (end-of-line)
          (if (looking-back ":[ \t]*\\(#.*\\)?$" (line-beginning-position))
              (setq cur-indent (+ cur-indent yapcad-dsl-indent-offset))))
        ;; Check if current line should dedent
        (save-excursion
          (forward-line 1)
          (beginning-of-line)
          (when (looking-at "^[ \t]*\\(return\\|emit\\|pass\\)\\b")
            nil))
        cur-indent))))

;;; Keymap

(defvar yapcad-dsl-mode-map
  (let ((map (make-sparse-keymap)))
    ;; Add any custom keybindings here
    map)
  "Keymap for `yapcad-dsl-mode'.")

;;; Mode Definition

;;;###autoload
(define-derived-mode yapcad-dsl-mode prog-mode "yapCAD-DSL"
  "Major mode for editing yapCAD DSL files.

\\{yapcad-dsl-mode-map}"
  :syntax-table yapcad-dsl-mode-syntax-table
  :group 'yapcad-dsl

  ;; Font lock
  (setq-local font-lock-defaults '(yapcad-dsl-font-lock-keywords))

  ;; Comments
  (setq-local comment-start "# ")
  (setq-local comment-end "")
  (setq-local comment-start-skip "#+ *")

  ;; Indentation
  (setq-local indent-line-function #'yapcad-dsl-indent-line)
  (setq-local indent-tabs-mode nil)
  (setq-local tab-width yapcad-dsl-indent-offset)

  ;; Electric indent
  (setq-local electric-indent-chars (cons ?: electric-indent-chars))

  ;; Paragraph handling
  (setq-local paragraph-start (concat "\\|[ \t]*$\\|" page-delimiter))
  (setq-local paragraph-separate "[ \t]*$\\|[ \t]*#"))

;;;###autoload
(add-to-list 'auto-mode-alist '("\\.dsl\\'" . yapcad-dsl-mode))

(provide 'yapcad-dsl-mode)

;;; yapcad-dsl-mode.el ends here
