"""
Type checker for the yapCAD DSL.

Traverses the AST and validates types, collecting diagnostics
for type errors, undefined identifiers, and other semantic issues.
"""

from typing import List, Optional, Dict, Any, Union
from dataclasses import dataclass

from .ast import (
    AstNode, Module, Command, FunctionDef, Parameter, Block,
    Statement, LetStatement, VarDecl, AssignmentStatement,
    RequireStatement, AssertStatement,
    EmitStatement, ForStatement, IfStatement,
    ExpressionStatement, ReturnStatement, PassStatement,
    PythonBlock, NativeBlock, NativeFunctionDecl, NativeFunction, Decorator,
    ElifBranch,
    Expression, Literal, Identifier, BinaryOp, UnaryOp,
    FunctionCall, MethodCall, MemberAccess, IndexAccess,
    ListLiteral, ListComprehension, RangeExpr, ConditionalExpr, IfExpr, MatchExpr,
    MatchArm, Pattern, LiteralPattern, IdentifierPattern, WildcardPattern,
    LambdaExpr, PythonExpr, DictLiteral,
    TypeNode, SimpleType, GenericType, OptionalType as AstOptionalType,
    UseStatement, ExportUseStatement, ImportScope,
)
from .tokens import TokenType, SourceSpan
from .types import (
    Type, PrimitiveType, GeometricPrimitiveType, CurveType,
    CompoundCurveType, SurfaceType, SolidType,
    ListType, DictType, OptionalTypeWrapper, FunctionType,
    ERROR, UNKNOWN, NONE,
    INT, FLOAT, BOOL, STRING,
    POINT, POINT2D, POINT3D, VECTOR, VECTOR2D, VECTOR3D, TRANSFORM,
    SOLID, REGION2D, DICT,
    resolve_type_name, make_list_type, make_optional_type,
    is_numeric, is_curve, is_geometry, common_type,
)
from .symbols import (
    SymbolTable, Symbol, SymbolKind, FunctionSignature,
)
from .meta_apply import (
    _ASSEMBLY_SCALAR_FIELDS,
    _ASSEMBLY_LIST_HELPERS,
    _OPERATION_SCALAR_FIELDS,
)
from .errors import (
    Diagnostic, DiagnosticCollector, ErrorSeverity,
    DslError, TypeError as DslTypeError,
)


@dataclass
class CheckResult:
    """Result of type checking a module."""
    diagnostics: List[Diagnostic]
    has_errors: bool
    has_warnings: bool
    has_python_blocks: bool  # Module contains Python blocks (requires review)


class TypeChecker:
    """
    Type checker for the yapCAD DSL.

    Traverses the AST and validates:
    - Type compatibility in assignments and function calls
    - Return type matching
    - Require expression boolean constraint
    - Emit target type matching command return type
    - Undefined identifier detection
    - Python block flagging
    """

    # Built-ins that convert one scalar to another.
    _CONVERSIONS = frozenset({"float", "int", "bool"})

    def __init__(self, max_errors: int = 20):
        self.symbols = SymbolTable()
        self.diagnostics = DiagnosticCollector()
        self.max_errors = max_errors
        self._current_command: Optional[Command] = None
        self._has_python_blocks = False
        # Call graph for recursion detection: command_name -> set of called command names
        self._call_graph: Dict[str, set] = {}
        # Set of command names (to distinguish from builtins/native functions)
        self._command_names: set = set()
        # What the module's 'use' statements bound, once they are resolved.
        self._imports: Optional[ImportScope] = None

    def check(self, module: Module) -> CheckResult:
        """Type check a complete module."""
        self._check_module(module)

        return CheckResult(
            diagnostics=self.diagnostics.diagnostics,
            has_errors=self.diagnostics.has_errors,
            has_warnings=self.diagnostics.has_warnings,
            has_python_blocks=self._has_python_blocks
        )

    # =========================================================================
    # Module/Command Checking
    # =========================================================================

    def _check_module(self, module: Module) -> None:
        """Check a complete module."""
        self._imports = module.imports
        self._check_import_scope(module)

        # First pass: register native block exports (they provide functions to commands)
        for native_block in module.native_blocks:
            self._register_native_block(native_block)

        # Register @native decorated functions
        for native_func in getattr(module, 'native_functions', []):
            self._register_native_function(native_func)

        # Second pass: register all commands/functions and track their names
        for command in module.commands:
            self._register_command(command)
            self._command_names.add(command.name)
            self._call_graph[command.name] = set()

        # Third pass: check command/function bodies (populates call graph)
        for command in module.commands:
            self._check_command(command)

        # Fourth pass: detect recursive call cycles and warn
        self._check_recursion(module)

    def _check_import_scope(self, module: Module) -> None:
        """Warn about imported names this module defines itself.

        The local definition wins, which is useful on purpose -- it is how a
        design overrides one command of a library -- but doing it by
        accident is how a call quietly reaches the wrong geometry, so say so.
        """
        scope = module.imports
        if scope is None:
            return
        spans = {command.name: command.span for command in module.commands}
        for name, qualified in scope.shadowed.items():
            offered = ", ".join(f"'{candidate}'" for candidate in qualified)
            self._warning(
                f"Command '{name}' is also imported ({offered}); this "
                "module's own definition is the one that will be called.",
                spans.get(name, module.span),
                "W290",
            )

    def _register_native_block(self, native_block: NativeBlock) -> None:
        """Register exported functions from a native block."""
        self._has_python_blocks = True  # Native blocks contain Python

        for func_decl in native_block.exports:
            return_type = self._resolve_type_node(func_decl.return_type)

            # Build function type from parameters
            param_types = []
            for param in func_decl.parameters:
                param_type = self._resolve_type_node(param.type_annotation)
                param_types.append(param_type)

            func_type = FunctionType(tuple(param_types), return_type)

            symbol = Symbol(
                name=func_decl.name,
                kind=SymbolKind.FUNCTION,
                type=func_type,
                span=func_decl.span
            )

            if not self.symbols.define(symbol):
                self._error(
                    f"Function '{func_decl.name}' is already defined",
                    func_decl.span,
                    "E205"
                )

        self._warning(
            "Native Python block requires manual review for type safety",
            native_block.span,
            "W212"
        )

    def _register_native_function(self, native_func: NativeFunction) -> None:
        """Register a @native decorated function."""
        self._has_python_blocks = True  # Native functions contain Python

        return_type = self._resolve_type_node(native_func.return_type)

        # Build function type from parameters
        param_types = []
        for param in native_func.parameters:
            if param.type_annotation is not None:
                param_type = self._resolve_type_node(param.type_annotation)
            else:
                param_type = UNKNOWN
            param_types.append(param_type)

        func_type = FunctionType(tuple(param_types), return_type)

        symbol = Symbol(
            name=native_func.name,
            kind=SymbolKind.FUNCTION,
            type=func_type,
            span=native_func.span
        )

        if not self.symbols.define(symbol):
            self._error(
                f"Function '{native_func.name}' is already defined",
                native_func.span,
                "E205"
            )

        self._warning(
            "Native function requires manual review for type safety",
            native_func.span,
            "W213"
        )

    def _register_command(self, command: Command) -> None:
        """Register a command/function in the symbol table."""
        # Handle optional return type (new Pythonic syntax)
        if command.return_type is not None:
            return_type = self._resolve_type_node(command.return_type)
        else:
            return_type = UNKNOWN  # Will be inferred

        # Build function type from parameters
        param_types = []
        for param in command.parameters:
            if param.type_annotation is not None:
                param_type = self._resolve_type_node(param.type_annotation)
            else:
                param_type = UNKNOWN  # Type inference
            param_types.append(param_type)

        func_type = FunctionType(tuple(param_types), return_type)

        symbol = Symbol(
            name=command.name,
            kind=SymbolKind.COMMAND,
            type=func_type,
            span=command.span
        )

        if not self.symbols.define(symbol):
            self._error(
                f"Command '{command.name}' is already defined",
                command.span,
                "E201"
            )

    def _check_command(self, command: Command) -> None:
        """Type check a command/function definition."""
        self._current_command = command
        self.symbols.push_scope(f"function {command.name}")

        # Register parameters
        for param in command.parameters:
            if param.type_annotation is not None:
                param_type = self._resolve_type_node(param.type_annotation)
            else:
                param_type = UNKNOWN
            symbol = Symbol(
                name=param.name,
                kind=SymbolKind.PARAMETER,
                type=param_type,
                span=param.span
            )
            if not self.symbols.define(symbol):
                self._error(
                    f"Duplicate parameter '{param.name}'",
                    param.span,
                    "E202"
                )

            # Check default value type
            if param.default_value is not None:
                default_type = self._check_expression(param.default_value)
                if param_type != UNKNOWN and not param_type.is_assignable_from(default_type):
                    self._error(
                        f"Default value type '{default_type}' is not assignable to "
                        f"parameter type '{param_type}'",
                        param.default_value.span,
                        "E203"
                    )

        # Check body
        self._check_block(command.body)

        # Validate @meta(...) hint keys (Step 3 — v1.1 checker wiring)
        if getattr(command, "meta_hint", None):
            self._check_meta_hint(command.meta_hint, command.span)

        self.symbols.pop_scope()
        self._current_command = None

    def _check_meta_hint(self, meta_hint: dict, span: "SourceSpan") -> None:  # noqa: F821
        """Validate keys in a ``@meta(...)`` decorator hint dict.

        Emits a W-series warning (not an error) for unknown namespaces or
        unrecognised fields within the ``assembly`` / ``operation`` namespaces.
        Unknown fields are stored verbatim for forward-compatibility at runtime,
        but a warning helps authors catch typos at check time.

        Error codes:
            W310 — unknown top-level namespace in @meta key
            W311 — unknown field within assembly namespace
            W312 — unknown field within operation namespace
        """
        _KNOWN_NAMESPACES = {
            "assembly", "operation", "component", "manufacturing",
            "procurement", "pmi", "magnet",
        }
        # ``magnet`` is stored verbatim in the metadata root and carried
        # into compound children (docs/metadata_namespace.rst, section 6a),
        # either whole (magnet={...}) or field by field (magnet.Br_T=...).
        _KNOWN_ROOT_FIELDS = {"layer", "tags", "material", "magnet"}

        _ASSEMBLY_KNOWN = (
            _ASSEMBLY_SCALAR_FIELDS | set(_ASSEMBLY_LIST_HELPERS.keys())
        )
        _OPERATION_KNOWN = _OPERATION_SCALAR_FIELDS | {"target_filter"}

        for key in meta_hint:
            if not isinstance(key, str):
                continue
            if "." in key:
                namespace, _, field = key.partition(".")
                if namespace not in _KNOWN_NAMESPACES:
                    self._warning(
                        f"@meta key '{key}': unknown namespace '{namespace}' "
                        f"(known: {', '.join(sorted(_KNOWN_NAMESPACES))})",
                        span,
                        "W310",
                    )
                elif namespace == "assembly" and field not in _ASSEMBLY_KNOWN:
                    self._warning(
                        f"@meta key '{key}': unknown field '{field}' in assembly namespace "
                        f"(known: {', '.join(sorted(_ASSEMBLY_KNOWN))})",
                        span,
                        "W311",
                    )
                elif namespace == "operation" and field not in _OPERATION_KNOWN:
                    self._warning(
                        f"@meta key '{key}': unknown field '{field}' in operation namespace "
                        f"(known: {', '.join(sorted(_OPERATION_KNOWN))})",
                        span,
                        "W312",
                    )
            elif key not in _KNOWN_ROOT_FIELDS:
                self._warning(
                    f"@meta key '{key}': unknown root field "
                    f"(known: {', '.join(sorted(_KNOWN_ROOT_FIELDS))})",
                    span,
                    "W310",
                )

    # =========================================================================
    # Statement Checking
    # =========================================================================

    def _check_block(self, block: Block) -> Optional[Type]:
        """Check a block of statements, returning the final expression type if any."""
        for stmt in block.statements:
            self._check_statement(stmt)

        if block.final_expression is not None:
            return self._check_expression(block.final_expression)

        return None

    def _check_statement(self, stmt: Statement) -> None:
        """Check a statement."""
        if self.diagnostics.error_count >= self.max_errors:
            return

        if isinstance(stmt, LetStatement):  # Also handles VarDecl (alias)
            self._check_let_statement(stmt)
        elif isinstance(stmt, AssignmentStatement):
            self._check_assignment_statement(stmt)
        elif isinstance(stmt, RequireStatement):  # Also handles AssertStatement (alias)
            self._check_require_statement(stmt)
        elif isinstance(stmt, EmitStatement):
            self._check_emit_statement(stmt)
        elif isinstance(stmt, ForStatement):
            self._check_for_statement(stmt)
        # NOTE: WhileStatement removed - while loops not supported for static verifiability
        elif isinstance(stmt, IfStatement):
            self._check_if_statement(stmt)
        elif isinstance(stmt, PassStatement):
            pass  # PassStatement has no semantic content to check
        elif isinstance(stmt, ExpressionStatement):
            self._check_expression(stmt.expression)
        elif isinstance(stmt, ReturnStatement):
            self._check_return_statement(stmt)
        elif isinstance(stmt, PythonBlock):
            self._check_python_block(stmt)
        else:
            self._warning(
                f"Unknown statement type: {type(stmt).__name__}",
                stmt.span,
                "W201"
            )

    @staticmethod
    def _accepts(target: Type, value: Type, expr) -> bool:
        """``target.is_assignable_from(value)``, except that an empty list
        literal takes the element type of the list it is assigned to:
        ``parts: list<solid> = []`` seeds a list that a loop fills (#80)."""
        if (isinstance(expr, ListLiteral) and not expr.elements
                and isinstance(target, ListType)):
            # Tell the interpreter too: an empty literal carries no element
            # to take a type from, and would otherwise be a list of int.
            expr.seeded_type = target
            return True
        return target.is_assignable_from(value)

    def _check_let_statement(self, stmt: LetStatement) -> None:
        """Check a let statement."""
        init_type = self._check_expression(stmt.initializer)
        previous = self.symbols.lookup(stmt.name)
        if (stmt.type_annotation is None and previous is not None
                and previous.kind in (SymbolKind.VARIABLE, SymbolKind.PARAMETER)):
            if not self._accepts(previous.type, init_type, stmt.initializer):
                self._error(
                    f"Cannot assign '{init_type}' to target of type '{previous.type}'",
                    stmt.initializer.span, "E212")
            return


        if stmt.type_annotation is not None:
            declared_type = self._resolve_type_node(stmt.type_annotation)
            if not self._accepts(declared_type, init_type, stmt.initializer):
                self._error(
                    f"Cannot assign '{init_type}' to variable of type '{declared_type}'",
                    stmt.initializer.span,
                    "E210"
                )
            var_type = declared_type
        else:
            var_type = init_type

        symbol = Symbol(
            name=stmt.name,
            kind=SymbolKind.VARIABLE,
            type=var_type,
            span=stmt.span,
            is_mutable=False
        )

        if not self.symbols.define(symbol):
            self._error(
                f"Variable '{stmt.name}' is already defined in this scope",
                stmt.span,
                "E211"
            )

    def _check_assignment_statement(self, stmt: AssignmentStatement) -> None:
        """Check an assignment statement."""
        target_type = self._check_expression(stmt.target)
        value_type = self._check_expression(stmt.value)

        if not self._accepts(target_type, value_type, stmt.value):
            self._error(
                f"Cannot assign '{value_type}' to target of type '{target_type}'",
                stmt.value.span,
                "E212"
            )

        # Check that target is an l-value (identifier or member/index access)
        if isinstance(stmt.target, Identifier):
            symbol = self.symbols.lookup(stmt.target.name)
            if symbol is not None and not symbol.is_mutable:
                # DSL variables are immutable by default, but reassignment is allowed
                # Update: actually, let's allow reassignment for now
                pass

    def _check_require_statement(self, stmt: RequireStatement) -> None:
        """Check a require statement."""
        cond_type = self._check_expression(stmt.condition)

        if cond_type != BOOL and cond_type != ERROR:
            self._error(
                f"Require condition must be boolean, got '{cond_type}'",
                stmt.condition.span,
                "E220"
            )

        if stmt.message is not None:
            msg_type = self._check_expression(stmt.message)
            if msg_type != STRING and msg_type != ERROR:
                self._error(
                    f"Require message must be string, got '{msg_type}'",
                    stmt.message.span,
                    "E221"
                )

    def _check_emit_statement(self, stmt: EmitStatement) -> None:
        """Check an emit statement."""
        value_type = self._check_expression(stmt.value)

        # Check that emit type matches command return type
        if self._current_command is not None and self._current_command.return_type is not None:
            return_type = self._resolve_type_node(self._current_command.return_type)
            if not return_type.is_assignable_from(value_type):
                self._error(
                    f"Emit value type '{value_type}' does not match command "
                    f"return type '{return_type}'",
                    stmt.value.span,
                    "E230"
                )

        # Check metadata if present
        # Metadata can be a DictLiteral (old syntax) or a plain dict (new kwargs syntax)
        if stmt.metadata is not None:
            if isinstance(stmt.metadata, DictLiteral):
                self._check_expression(stmt.metadata)
            elif isinstance(stmt.metadata, dict):
                # New syntax: emit value, name="x", material="y"
                # metadata is stored as a dict of key -> expression
                for key, expr in stmt.metadata.items():
                    self._check_expression(expr)

    def _check_for_statement(self, stmt: ForStatement) -> None:
        """Check a for statement."""
        iterable_type = self._check_expression(stmt.iterable)

        # Determine element type from iterable
        if isinstance(iterable_type, ListType):
            elem_type = iterable_type.element_type
        elif isinstance(iterable_type, RangeExpr):
            elem_type = INT
        else:
            # Range expressions parsed as RangeExpr, check for int range
            elem_type = INT  # Assume numeric iteration

        # Create new scope for loop body
        self.symbols.push_scope("for loop")

        symbol = Symbol(
            name=stmt.variable,
            kind=SymbolKind.VARIABLE,
            type=elem_type,
            span=stmt.span,
            is_mutable=False
        )
        self.symbols.define(symbol)

        self._check_block(stmt.body)

        self.symbols.pop_scope()

    # NOTE: _check_while_statement removed - while loops not supported for static verifiability

    def _check_if_statement(self, stmt: IfStatement) -> None:
        """Check a block-level if statement."""
        cond_type = self._check_expression(stmt.condition)

        if cond_type != BOOL and cond_type != ERROR:
            self._error(
                f"If condition must be boolean, got '{cond_type}'",
                stmt.condition.span,
                "E226"
            )

        # Check then branch
        self.symbols.push_scope("if then")
        self._check_block(stmt.then_branch)
        self.symbols.pop_scope()

        # Check elif branches
        for elif_branch in stmt.elif_branches:
            elif_cond_type = self._check_expression(elif_branch.condition)
            if elif_cond_type != BOOL and elif_cond_type != ERROR:
                self._error(
                    f"Elif condition must be boolean, got '{elif_cond_type}'",
                    elif_branch.condition.span,
                    "E227"
                )
            self.symbols.push_scope("elif")
            self._check_block(elif_branch.body)
            self.symbols.pop_scope()

        # Check else branch if present
        if stmt.else_branch is not None:
            self.symbols.push_scope("else")
            self._check_block(stmt.else_branch)
            self.symbols.pop_scope()

    def _check_return_statement(self, stmt: ReturnStatement) -> None:
        """Reject a ``return`` statement in DSL code.

        A DSL command returns its value with ``emit``. A ``return`` inside a
        ``python { ... }`` block is part of that block's raw source and never
        reaches the checker as a statement, so any ``ReturnStatement`` seen
        here is outside a Python block.
        """
        if stmt.value is not None:
            self._check_expression(stmt.value)
        self._error(
            "'return' is not a DSL statement; use 'emit' to return a "
            "value from a command",
            stmt.span,
            "E231"
        )

    def _check_python_block(self, stmt: PythonBlock) -> None:
        """Check a Python block (just flag it for review)."""
        self._has_python_blocks = True
        self._warning(
            "Python block requires manual review for type safety",
            stmt.span,
            "W210"
        )

    # =========================================================================
    # Expression Checking
    # =========================================================================

    def _check_expression(self, expr: Expression) -> Type:
        """Check an expression and return its type."""
        if self.diagnostics.error_count >= self.max_errors:
            return ERROR

        if isinstance(expr, Literal):
            return self._check_literal(expr)
        elif isinstance(expr, Identifier):
            return self._check_identifier(expr)
        elif isinstance(expr, BinaryOp):
            return self._check_binary_op(expr)
        elif isinstance(expr, UnaryOp):
            return self._check_unary_op(expr)
        elif isinstance(expr, FunctionCall):
            return self._check_function_call(expr)
        elif isinstance(expr, MethodCall):
            return self._check_method_call(expr)
        elif isinstance(expr, MemberAccess):
            return self._check_member_access(expr)
        elif isinstance(expr, IndexAccess):
            return self._check_index_access(expr)
        elif isinstance(expr, ListLiteral):
            return self._check_list_literal(expr)
        elif isinstance(expr, ListComprehension):
            return self._check_list_comprehension(expr)
        elif isinstance(expr, RangeExpr):
            return self._check_range_expr(expr)
        elif isinstance(expr, ConditionalExpr):
            return self._check_conditional_expr(expr)
        elif isinstance(expr, IfExpr):
            return self._check_if_expr(expr)
        elif isinstance(expr, MatchExpr):
            return self._check_match_expr(expr)
        elif isinstance(expr, DictLiteral):
            return self._check_dict_literal(expr)
        elif isinstance(expr, LambdaExpr):
            return self._check_lambda_expr(expr)
        elif isinstance(expr, PythonExpr):
            return self._check_python_expr(expr)
        else:
            self._warning(
                f"Unknown expression type: {type(expr).__name__}",
                expr.span,
                "W220"
            )
            return ERROR

    def _check_literal(self, expr: Literal) -> Type:
        """Check a literal and return its type."""
        if expr.literal_type == TokenType.INT_LITERAL:
            return INT
        elif expr.literal_type == TokenType.FLOAT_LITERAL:
            return FLOAT
        elif expr.literal_type == TokenType.STRING_LITERAL:
            return STRING
        elif expr.literal_type == TokenType.BOOL_LITERAL:
            return BOOL
        else:
            return ERROR

    def _check_identifier(self, expr: Identifier) -> Type:
        """Check an identifier reference."""
        # First check local symbols
        symbol = self.symbols.lookup(expr.name)
        if symbol is not None:
            return symbol.type

        # Check if it's a type used as constructor (e.g., point(...))
        type_val = resolve_type_name(expr.name)
        if type_val is not None:
            # Types used as identifiers are constructors
            return UNKNOWN  # Will be resolved in function call

        # Check if it's a built-in function
        if self.symbols.is_builtin(expr.name):
            return UNKNOWN  # Function type, resolved in call

        self._error(
            f"Undefined identifier '{expr.name}'",
            expr.span,
            "E240"
        )
        return ERROR

    def _check_binary_op(self, expr: BinaryOp) -> Type:
        """Check a binary operation."""
        left_type = self._check_expression(expr.left)
        right_type = self._check_expression(expr.right)

        op = expr.operator

        # Arithmetic operators
        if op in (TokenType.PLUS, TokenType.MINUS, TokenType.STAR,
                  TokenType.SLASH, TokenType.PERCENT, TokenType.DOUBLE_SLASH,
                  TokenType.DOUBLE_STAR):
            if is_numeric(left_type) and is_numeric(right_type):
                # int op int -> int (except for division), int op float -> float
                # // (integer division) always returns int
                # ** (power) follows standard type promotion
                if op == TokenType.DOUBLE_SLASH:
                    return INT  # Integer division always returns int
                if left_type == FLOAT or right_type == FLOAT or op == TokenType.SLASH:
                    return FLOAT
                return INT
            # Vector/point arithmetic
            if isinstance(left_type, GeometricPrimitiveType) and is_numeric(right_type):
                return left_type  # scalar multiplication
            if isinstance(left_type, GeometricPrimitiveType) and isinstance(right_type, GeometricPrimitiveType):
                if op in (TokenType.PLUS, TokenType.MINUS):
                    return common_type(left_type, right_type) or left_type

            # List concatenation with +
            if op == TokenType.PLUS and isinstance(left_type, ListType) and isinstance(right_type, ListType):
                # Lists of compatible element types can be concatenated
                elem_common = common_type(left_type.element_type, right_type.element_type)
                if elem_common is not None:
                    return make_list_type(elem_common)
                # If no common type, use left element type
                return left_type

            if left_type != ERROR and right_type != ERROR:
                self._error(
                    f"Cannot apply '{op.name}' to '{left_type}' and '{right_type}'",
                    expr.span,
                    "E250"
                )
            return ERROR

        # Comparison operators
        if op in (TokenType.LT, TokenType.GT, TokenType.LE, TokenType.GE):
            if is_numeric(left_type) and is_numeric(right_type):
                return BOOL
            if left_type != ERROR and right_type != ERROR:
                self._error(
                    f"Cannot compare '{left_type}' and '{right_type}' with '{op.name}'",
                    expr.span,
                    "E251"
                )
            return ERROR

        # Equality operators
        if op in (TokenType.EQ, TokenType.NE):
            # Most types can be compared for equality
            return BOOL

        # Logical operators
        if op in (TokenType.AND, TokenType.OR):
            if left_type != BOOL and left_type != ERROR:
                self._error(
                    f"Left operand of '{op.name}' must be boolean, got '{left_type}'",
                    expr.left.span,
                    "E252"
                )
            if right_type != BOOL and right_type != ERROR:
                self._error(
                    f"Right operand of '{op.name}' must be boolean, got '{right_type}'",
                    expr.right.span,
                    "E253"
                )
            return BOOL

        return ERROR

    def _check_unary_op(self, expr: UnaryOp) -> Type:
        """Check a unary operation."""
        operand_type = self._check_expression(expr.operand)

        if expr.operator == TokenType.NOT:
            if operand_type != BOOL and operand_type != ERROR:
                self._error(
                    f"Operand of '!' must be boolean, got '{operand_type}'",
                    expr.operand.span,
                    "E260"
                )
            return BOOL

        if expr.operator == TokenType.MINUS:
            if is_numeric(operand_type):
                return operand_type
            if isinstance(operand_type, GeometricPrimitiveType):
                return operand_type  # Negating vectors/points
            if operand_type != ERROR:
                self._error(
                    f"Cannot negate '{operand_type}'",
                    expr.operand.span,
                    "E261"
                )
            return ERROR

        return ERROR

    def _check_function_call(self, expr: FunctionCall) -> Type:
        """Check a function call."""
        # Get the callee name
        callee_name = None
        if isinstance(expr.callee, Identifier):
            callee_name = expr.callee.name

        if callee_name is None:
            # Complex callee expression
            callee_type = self._check_expression(expr.callee)
            return UNKNOWN

        # Check for built-in function
        builtin = self.symbols.lookup_builtin(callee_name)
        if builtin is not None:
            return self._check_builtin_call(builtin, expr)

        # Check for user-defined command or native function
        symbol = self.symbols.lookup(callee_name)
        if symbol is not None and symbol.kind in (SymbolKind.COMMAND, SymbolKind.FUNCTION):
            # Track command-to-command calls for recursion detection
            if (callee_name in self._command_names and
                self._current_command is not None and
                self._current_command.name in self._call_graph):
                self._call_graph[self._current_command.name].add(callee_name)

            if isinstance(symbol.type, FunctionType):
                # Check argument count and types for native functions
                func_type = symbol.type
                for i, arg in enumerate(expr.arguments):
                    arg_type = self._check_expression(arg)
                    if i < len(func_type.param_types):
                        param_type = func_type.param_types[i]
                        if param_type != UNKNOWN and not param_type.is_assignable_from(arg_type):
                            if arg_type != ERROR:
                                self._error(
                                    f"Argument {i+1} expects '{param_type}', got '{arg_type}'",
                                    arg.span,
                                    "E274"
                                )
                return func_type.return_type
            return UNKNOWN

        # A type name with no built-in of the same name (solid, string, ...)
        # is not callable: the runtime has nothing to run for it.
        if resolve_type_name(callee_name) is not None:
            for arg in expr.arguments:
                self._check_expression(arg)
            for arg in expr.named_arguments.values():
                self._check_expression(arg)
            hint = ("use str(...) to make a string" if callee_name == "string"
                    else "it has no constructor")
            self._error(
                f"'{callee_name}' is a type, not a function; {hint}",
                expr.callee.span,
                "E270"
            )
            return ERROR

        ambiguous = (
            self._imports.conflict_message(callee_name)
            if self._imports is not None else None
        )
        if ambiguous is not None:
            self._error(ambiguous, expr.callee.span, "E291")
            return ERROR

        self._error(
            f"Unknown function '{callee_name}'",
            expr.callee.span,
            "E270"
        )
        return ERROR

    def _check_builtin_call(self, sig: FunctionSignature, expr: FunctionCall) -> Type:
        """Check a call to a built-in function."""
        assigned_params = set()

        if not sig.is_variadic and len(expr.arguments) > len(sig.params):
            self._error(
                f"Function '{sig.name}' accepts at most {len(sig.params)} "
                f"arguments, got {len(expr.arguments)}",
                expr.span,
                "E271",
            )

        # Check argument types and collect them for type inference
        arg_types = []
        for i, arg in enumerate(expr.arguments):
            arg_type = self._check_expression(arg)
            arg_types.append(arg_type)
            if i < len(sig.params):
                param_name, param_type, _ = sig.params[i]
                assigned_params.add(param_name)
                if param_type != UNKNOWN and not param_type.is_assignable_from(arg_type):
                    if arg_type != ERROR:
                        self._error(
                            f"Argument '{param_name}' expects '{param_type}', "
                            f"got '{arg_type}'",
                            arg.span,
                            "E272"
                        )
                allowed_values = sig.literal_values.get(param_name)
                if allowed_values is not None and isinstance(arg, Literal):
                    if arg.value not in allowed_values:
                        allowed = ", ".join(
                            sorted(repr(value) for value in allowed_values)
                        )
                        self._error(
                            f"Argument '{param_name}' to function '{sig.name}' has "
                            f"unknown value {arg.value!r}; expected one of {allowed}",
                            arg.span,
                            "E276",
                        )

        # Check named arguments
        params_by_name = {p[0]: p for p in sig.params}
        for name, arg in expr.named_arguments.items():
            arg_type = self._check_expression(arg)
            if name not in params_by_name:
                self._error(
                    f"Unknown parameter '{name}' for function '{sig.name}'",
                    arg.span,
                    "E273"
                )
                continue

            if name in assigned_params:
                self._error(
                    f"Function '{sig.name}' received multiple values for argument '{name}'",
                    arg.span,
                    "E275",
                )
                continue

            assigned_params.add(name)
            _, param_type, _ = params_by_name[name]
            if param_type != UNKNOWN and not param_type.is_assignable_from(arg_type):
                if arg_type != ERROR:
                    self._error(
                        f"Argument '{name}' expects '{param_type}', got '{arg_type}'",
                        arg.span,
                        "E272",
                    )

            allowed_values = sig.literal_values.get(name)
            if allowed_values is not None and isinstance(arg, Literal):
                if arg.value not in allowed_values:
                    allowed = ", ".join(sorted(repr(value) for value in allowed_values))
                    self._error(
                        f"Argument '{name}' to function '{sig.name}' has unknown "
                        f"value {arg.value!r}; expected one of {allowed}",
                        arg.span,
                        "E276",
                    )

        for param_name, _, default in sig.params:
            if default is None and param_name not in assigned_params:
                self._error(
                    f"Function '{sig.name}' is missing required argument '{param_name}'",
                    expr.span,
                    "E271",
                )

        # The scalar conversions take any one scalar, which the signature
        # (one parameter of unknown type) cannot say on its own.
        if sig.name in self._CONVERSIONS and arg_types:
            arg_type = arg_types[0]
            if arg_type not in (INT, FLOAT, BOOL, STRING, UNKNOWN, ERROR):
                self._error(
                    f"Argument 'value' to '{sig.name}' must be an int, "
                    f"float, bool or string, got '{arg_type}'",
                    expr.arguments[0].span,
                    "E272",
                )

        # Infer return type for list functions based on argument types
        return_type = sig.return_type
        if isinstance(return_type, ListType) and return_type.element_type == UNKNOWN:
            # Functions that return list<unknown> need type inference
            if sig.name in ('concat', 'append'):
                # The element type comes from whichever operand knows it, so
                # an empty seed does not erase it: concat([], [p]) and
                # append([], p) are both lists of p's type.
                known = [t for t in arg_types[:1] if isinstance(t, ListType)
                         and t.element_type != UNKNOWN]
                if not known and len(arg_types) > 1:
                    second = arg_types[1]
                    if sig.name == 'append' and second not in (UNKNOWN, ERROR):
                        known = [make_list_type(second)]
                    elif (isinstance(second, ListType)
                          and second.element_type != UNKNOWN):
                        known = [second]
                if known:
                    return_type = known[0]
                if (sig.name == 'append' and len(arg_types) > 1
                        and isinstance(arg_types[0], ListType)
                        and arg_types[0].element_type not in (UNKNOWN, ERROR)
                        and arg_types[1] not in (UNKNOWN, ERROR)
                        and not arg_types[0].element_type.is_assignable_from(arg_types[1])):
                    self._error(
                        f"Cannot append '{arg_types[1]}' to '{arg_types[0]}'",
                        expr.span, "E272")
            elif sig.name in ('reverse', 'flatten'):
                if arg_types and isinstance(arg_types[0], ListType):
                    if sig.name == 'flatten' and isinstance(arg_types[0].element_type, ListType):
                        # flatten: list<list<T>> -> list<T>
                        return_type = arg_types[0].element_type
                    else:
                        # concat, reverse: list<T> -> list<T>
                        return_type = arg_types[0]
            elif sig.name in ('radial_pattern', 'linear_pattern'):
                # Pattern functions: T -> list<T> (first arg is the shape)
                if arg_types:
                    return_type = ListType(arg_types[0])

        if sig.name in ('min', 'max'):
            # Variadic: every argument past the declared ones is a number
            # too, and, as at run time, the result is an int only when every
            # argument is.
            for arg, arg_type in zip(expr.arguments[len(sig.params):],
                                     arg_types[len(sig.params):]):
                if (arg_type != ERROR
                        and not FLOAT.is_assignable_from(arg_type)):
                    self._error(
                        f"Function '{sig.name}' expects numbers, "
                        f"got '{arg_type}'",
                        arg.span,
                        "E272",
                    )
            if arg_types and all(t == INT for t in arg_types):
                return_type = INT

        return return_type

    def _check_recursion(self, module: Module) -> None:
        """Detect recursive cycles in the call graph and emit warnings.

        Uses depth-first search to find strongly connected components (cycles)
        in the command call graph.
        """
        # Find all cycles using DFS
        visited = set()
        rec_stack = set()  # Current recursion stack
        cycles_found = []

        def find_cycles(node: str, path: list) -> None:
            """DFS to find cycles starting from node."""
            if node in rec_stack:
                # Found a cycle - extract it from path
                cycle_start = path.index(node)
                cycle = path[cycle_start:] + [node]
                cycles_found.append(cycle)
                return
            if node in visited:
                return

            visited.add(node)
            rec_stack.add(node)
            path.append(node)

            for callee in self._call_graph.get(node, set()):
                find_cycles(callee, path)

            path.pop()
            rec_stack.remove(node)

        # Start DFS from each command
        for cmd_name in self._command_names:
            if cmd_name not in visited:
                find_cycles(cmd_name, [])

        # Emit warnings for detected cycles
        for cycle in cycles_found:
            # Find the command AST node for the first command in cycle
            cmd_span = None
            for cmd in module.commands:
                if cmd.name == cycle[0]:
                    cmd_span = cmd.span
                    break

            if len(cycle) == 2 and cycle[0] == cycle[1]:
                # Direct self-recursion: A -> A
                self._warning(
                    f"Command '{cycle[0]}' is directly recursive. "
                    f"Runtime depth is limited to YAPCAD_DSL_RECURSION_LIMIT (default 100).",
                    cmd_span,
                    "W301"
                )
            else:
                # Mutual recursion: A -> B -> ... -> A
                cycle_str = " -> ".join(cycle)
                self._warning(
                    f"Recursive call cycle detected: {cycle_str}. "
                    f"Runtime depth is limited to YAPCAD_DSL_RECURSION_LIMIT (default 100).",
                    cmd_span,
                    "W302"
                )

    def _as_namespaced_call(self, expr: MethodCall):
        """``expr`` rewritten as a ``namespace.command`` call, or None.

        A variable of the same name wins, so that an ordinary method call on
        a value is never mistaken for an import namespace.
        """
        if not isinstance(expr.object, Identifier):
            return None
        existing = self.symbols.lookup(expr.object.name)
        if existing is not None and existing.kind in (
            SymbolKind.VARIABLE, SymbolKind.PARAMETER
        ):
            return None
        name = f"{expr.object.name}.{expr.method}"
        symbol = self.symbols.lookup(name)
        if symbol is None or symbol.kind not in (
            SymbolKind.COMMAND, SymbolKind.FUNCTION
        ):
            return None
        return FunctionCall(
            span=expr.span,
            callee=Identifier(span=expr.object.span, name=name),
            arguments=expr.arguments,
            named_arguments=expr.named_arguments,
        )

    def _ambiguous_namespaced_call(self, expr: MethodCall) -> Optional[str]:
        """Why ``ns.NAME(...)`` names no command, when that is an ambiguity."""
        if self._imports is None or not isinstance(expr.object, Identifier):
            return None
        return self._imports.conflict_message(
            f"{expr.object.name}.{expr.method}"
        )

    def _check_method_call(self, expr: MethodCall) -> Type:
        """Check a method call.

        ``lib.PART(...)`` parses as a method call on a variable named
        ``lib``; when there is no such variable but an import is aliased to
        that name, it is a namespaced command call instead.
        """
        namespaced = self._as_namespaced_call(expr)
        if namespaced is not None:
            return self._check_function_call(namespaced)

        ambiguous = self._ambiguous_namespaced_call(expr)
        if ambiguous is not None:
            self._error(ambiguous, expr.span, "E291")
            return ERROR

        # Method-call syntax on a value (``s.translate(...)``) is not
        # supported: the runtime has no methods, so a call the checker let
        # through would only fail when the program ran.  The receiver and
        # arguments are still checked so their own errors are reported.
        obj_type = self._check_expression(expr.object)
        for arg in expr.arguments:
            self._check_expression(arg)
        for arg in expr.named_arguments.values():
            self._check_expression(arg)

        receiver = (expr.object.name if isinstance(expr.object, Identifier)
                    else "value")
        if self.symbols.lookup_builtin(expr.method) is not None:
            hint = (f"use the function form instead, e.g. "
                    f"{expr.method}({receiver}, ...)")
        else:
            hint = "call a built-in function with the value as an argument"
        type_text = ("" if obj_type in (ERROR, UNKNOWN)
                     else f" on '{obj_type}'")
        self._error(
            f"Method calls are not supported: "
            f"'.{expr.method}(...)'{type_text}; {hint}",
            expr.span,
            "E280",
        )
        return ERROR

    def _check_member_access(self, expr: MemberAccess) -> Type:
        """Check member access (e.g., point.x)."""
        obj_type = self._check_expression(expr.object)

        # Known member accesses
        if isinstance(obj_type, GeometricPrimitiveType):
            if obj_type.name.startswith("point") or obj_type.name.startswith("vector"):
                if expr.member in ("x", "y", "z"):
                    return FLOAT

        if obj_type != ERROR:
            self._error(
                f"Type '{obj_type}' has no member '{expr.member}'",
                expr.span,
                "E290"
            )
        return ERROR

    def _check_index_access(self, expr: IndexAccess) -> Type:
        """Check index access (e.g., list[0])."""
        obj_type = self._check_expression(expr.object)
        idx_type = self._check_expression(expr.index)

        if idx_type != INT and idx_type != ERROR:
            self._error(
                f"Index must be integer, got '{idx_type}'",
                expr.index.span,
                "E291"
            )

        if isinstance(obj_type, ListType):
            return obj_type.element_type

        if obj_type != ERROR:
            self._error(
                f"Cannot index into '{obj_type}'",
                expr.object.span,
                "E292"
            )
        return ERROR

    def _check_list_literal(self, expr: ListLiteral) -> Type:
        """Check a list literal."""
        if not expr.elements:
            return make_list_type(UNKNOWN)

        # Infer element type from first element
        elem_type = self._check_expression(expr.elements[0])

        for i, elem in enumerate(expr.elements[1:], start=1):
            t = self._check_expression(elem)
            if not elem_type.is_assignable_from(t):
                ct = common_type(elem_type, t)
                if ct is not None:
                    elem_type = ct
                else:
                    self._error(
                        f"List element {i} has type '{t}', expected '{elem_type}'",
                        elem.span,
                        "E293"
                    )

        return make_list_type(elem_type)

    def _check_list_comprehension(self, expr: ListComprehension) -> Type:
        """Check a list comprehension with one or more for clauses.

        Supports:
            [expr for x in xs]
            [expr for x in xs if cond]
            [expr for x in xs for y in ys]
            [expr for x in xs if c1 for y in ys if c2]
        """
        # Create a single scope for all comprehension variables
        self.symbols.push_scope("list comprehension")

        # Process each clause in order (left-to-right = outer-to-inner loop)
        for clause in expr.clauses:
            # Check the iterable expression (can reference earlier clause variables)
            iterable_type = self._check_expression(clause.iterable)

            # Determine element type from iterable
            if isinstance(iterable_type, ListType):
                iter_elem_type = iterable_type.element_type
            else:
                iter_elem_type = INT  # Assume range

            # Define the loop variable for this clause
            symbol = Symbol(
                name=clause.variable,
                kind=SymbolKind.VARIABLE,
                type=iter_elem_type,
                span=clause.span
            )
            self.symbols.define(symbol)

            # Check all conditions for this clause
            for condition in clause.conditions:
                cond_type = self._check_expression(condition)
                if cond_type != BOOL and cond_type != ERROR:
                    self._error(
                        f"Comprehension condition must be boolean, got '{cond_type}'",
                        condition.span,
                        "E294"
                    )

        # Check element expression (can reference all clause variables)
        elem_type = self._check_expression(expr.element_expr)

        self.symbols.pop_scope()

        return make_list_type(elem_type)

    def _check_range_expr(self, expr: RangeExpr) -> Type:
        """Check a range expression (e.g., 0..10)."""
        start_type = self._check_expression(expr.start)
        end_type = self._check_expression(expr.end)

        if start_type != INT and start_type != ERROR:
            self._error(
                f"Range start must be integer, got '{start_type}'",
                expr.start.span,
                "E295"
            )
        if end_type != INT and end_type != ERROR:
            self._error(
                f"Range end must be integer, got '{end_type}'",
                expr.end.span,
                "E296"
            )

        return make_list_type(INT)

    def _check_conditional_expr(self, expr: ConditionalExpr) -> Type:
        """Check a ternary conditional expression (e.g., x if cond else y)."""
        cond_type = self._check_expression(expr.condition)
        if cond_type != BOOL and cond_type != ERROR:
            self._error(
                f"Conditional expression requires boolean condition, got '{cond_type}'",
                expr.condition.span,
                "E310"
            )

        true_type = self._check_expression(expr.true_branch)
        false_type = self._check_expression(expr.false_branch)

        # Both branches must have compatible types
        if true_type != ERROR and false_type != ERROR:
            ct = common_type(true_type, false_type)
            if ct is None and true_type != false_type:
                self._error(
                    f"Conditional branches have incompatible types: '{true_type}' and '{false_type}'",
                    expr.span,
                    "E311"
                )
                return true_type  # Return first branch type as fallback
            return ct if ct is not None else true_type

        return true_type if true_type != ERROR else false_type

    def _check_if_expr(self, expr: IfExpr) -> Type:
        """Check an if expression."""
        cond_type = self._check_expression(expr.condition)
        if cond_type != BOOL and cond_type != ERROR:
            self._error(
                f"If condition must be boolean, got '{cond_type}'",
                expr.condition.span,
                "E297"
            )

        then_type = self._check_block(expr.then_branch)

        if expr.else_branch is not None:
            if isinstance(expr.else_branch, Block):
                else_type = self._check_block(expr.else_branch)
            else:  # IfExpr (else if)
                else_type = self._check_if_expr(expr.else_branch)

            # Types should match
            if then_type and else_type:
                ct = common_type(then_type, else_type)
                if ct is None and then_type != ERROR and else_type != ERROR:
                    self._warning(
                        f"If branches have different types: '{then_type}' and '{else_type}'",
                        expr.span,
                        "W230"
                    )
                return ct or then_type

        return then_type or UNKNOWN

    def _check_match_expr(self, expr: MatchExpr) -> Type:
        """Check a match expression."""
        subject_type = self._check_expression(expr.subject)

        result_type: Optional[Type] = None

        for arm in expr.arms:
            # Check pattern (just validate it)
            self._check_pattern(arm.pattern, subject_type)

            # Check body
            arm_type = self._check_expression(arm.body)

            if result_type is None:
                result_type = arm_type
            else:
                ct = common_type(result_type, arm_type)
                if ct is not None:
                    result_type = ct

        return result_type or UNKNOWN

    def _check_pattern(self, pattern: Pattern, expected_type: Type) -> None:
        """Check a match pattern."""
        if isinstance(pattern, LiteralPattern):
            lit_type = self._check_literal(pattern.value)
            if not expected_type.is_assignable_from(lit_type):
                self._warning(
                    f"Pattern type '{lit_type}' may not match subject type '{expected_type}'",
                    pattern.span,
                    "W231"
                )
        elif isinstance(pattern, IdentifierPattern):
            # Binding pattern - introduces variable in arm scope
            # For now, just note it
            pass
        elif isinstance(pattern, WildcardPattern):
            # Always matches
            pass

    def _check_dict_literal(self, expr: DictLiteral) -> Type:
        """Check a dictionary literal."""
        for key, value in expr.entries.items():
            self._check_expression(value)
        return DICT

    def _check_lambda_expr(self, expr: LambdaExpr) -> Type:
        """Check a lambda expression."""
        # Create scope for lambda parameters
        self.symbols.push_scope("lambda")

        for param in expr.parameters:
            symbol = Symbol(
                name=param,
                kind=SymbolKind.PARAMETER,
                type=UNKNOWN,  # Type inference would happen here
                span=expr.span
            )
            self.symbols.define(symbol)

        body_type = self._check_expression(expr.body)

        self.symbols.pop_scope()

        param_types = tuple(UNKNOWN for _ in expr.parameters)
        return FunctionType(param_types, body_type)

    def _check_python_expr(self, expr: PythonExpr) -> Type:
        """Check a Python expression."""
        self._has_python_blocks = True
        self._warning(
            "Python expression requires manual review for type safety",
            expr.span,
            "W211"
        )
        return self._resolve_type_node(expr.return_type)

    # =========================================================================
    # Type Resolution
    # =========================================================================

    def _resolve_type_node(self, node: Optional[TypeNode]) -> Type:
        """Resolve an AST type node to a Type instance."""
        if node is None:
            return UNKNOWN  # Type will be inferred

        if isinstance(node, SimpleType):
            resolved = resolve_type_name(node.name)
            if resolved is None:
                self._error(
                    f"Unknown type '{node.name}'",
                    node.span,
                    "E299"
                )
                return ERROR
            return resolved

        elif isinstance(node, GenericType):
            if node.name == "list":
                if len(node.type_args) != 1:
                    self._error(
                        f"list<T> requires exactly one type argument",
                        node.span,
                        "E298"
                    )
                    return ERROR
                elem_type = self._resolve_type_node(node.type_args[0])
                return make_list_type(elem_type)
            else:
                self._error(
                    f"Unknown generic type '{node.name}'",
                    node.span,
                    "E297"
                )
                return ERROR

        elif isinstance(node, AstOptionalType):
            inner = self._resolve_type_node(node.inner)
            return make_optional_type(inner)

        return ERROR

    # =========================================================================
    # Diagnostics
    # =========================================================================

    def _error(self, message: str, span: SourceSpan, code: str) -> None:
        """Record an error diagnostic."""
        self.diagnostics.add(Diagnostic(
            code=code,
            message=message,
            severity=ErrorSeverity.ERROR,
            span=span
        ))

    def _warning(self, message: str, span: SourceSpan, code: str) -> None:
        """Record a warning diagnostic."""
        self.diagnostics.add(Diagnostic(
            code=code,
            message=message,
            severity=ErrorSeverity.WARNING,
            span=span
        ))


def check(module: Module, max_errors: int = 20,
          source_dir: Optional[str] = None) -> CheckResult:
    """
    Convenience function to type check a module.

    Args:
        module: The parsed module AST
        max_errors: Maximum errors before stopping (default 20)
        source_dir: Directory containing the source file, used to resolve
                    ``use`` statements before type-checking. Without it, a
                    module with imports cannot be checked, and says so.

    Returns:
        CheckResult with diagnostics
    """
    from .modules import resolve_uses

    if module.uses:
        merge = resolve_uses(module, source_dir)
        if not merge.success:
            # Report the import failure itself. Checking the unresolved
            # module instead would bury it under a list of unknown-function
            # errors, and -- worse -- a module whose only fault is a bad
            # import would check clean.
            return CheckResult(
                diagnostics=[Diagnostic(
                    code="E290",
                    message=merge.error_message,
                    severity=ErrorSeverity.ERROR,
                    span=module.span,
                )],
                has_errors=True,
                has_warnings=False,
                has_python_blocks=bool(module.native_blocks),
            )
        module = merge.merged_module

    checker = TypeChecker(max_errors=max_errors)
    return checker.check(module)
