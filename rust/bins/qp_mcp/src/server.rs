//! The MCP transports: `rmcp` over stdio (the default) and, opt-in,
//! streamable HTTP on a loopback address behind a bearer token.
//!
//! The server owns an [`Env`] and the gate flags and does nothing else:
//! `tools/list` is rendered from [`qp_mcp_core::tools::TOOLS`], and
//! `tools/call` forwards to [`qp_mcp_core::tools::dispatch`] on the blocking
//! pool (a tool reads files, or starts a Python index search, so it must not
//! stall the protocol task).
//!
//! A tool failure is a **tool-level error** (`isError: true` with a
//! `{"code", "message"}` body), not a JSON-RPC error: the caller has to be
//! able to read why `qp_get` refused, and clients render protocol errors
//! opaquely. Only a dispatch panic becomes an internal error.
//!
//! # Why HTTP exists at all
//!
//! stdio is the transport a harness launches and the only one a normal session
//! uses. Streamable HTTP exists for the client that cannot start a process
//! (a remote editor, a container). It is never a default, and the policy is
//! enforced here rather than documented: the address must be a loopback one,
//! and every request must carry a bearer token (`ai/mcp.md` §3, decision D6).
//! rmcp's own `allowed_hosts` default already rejects a non-loopback `Host`,
//! so DNS rebinding does not get a second chance.

use std::net::SocketAddr;
use std::sync::Arc;

use qp_mcp_core::read::Gates;
use qp_mcp_core::{Env, Error, Result, VERSION, tools};
use rmcp::model::{
    CallToolRequestParams, CallToolResponse, CallToolResult, ContentBlock, Implementation,
    JsonObject, ListToolsResult, PaginatedRequestParams, ServerCapabilities, ServerConfig,
    Tool as McpTool,
};
use rmcp::service::{RequestContext, RoleServer};
use rmcp::transport::streamable_http_server::{
    StreamableHttpServerConfig, StreamableHttpService, session::local::LocalSessionManager,
};
use rmcp::{ErrorData as McpError, ServerHandler, ServiceExt};
use serde_json::{Value, json};

/// The environment variable an `--http` server reads its token from.
///
/// Preferred over `--token`, because an argument is visible in `ps`.
pub const TOKEN_ENV: &str = "QP_MCP_HTTP_TOKEN";

/// How the server talks to its client.
#[derive(Debug)]
pub enum Transport {
    /// MCP over stdin/stdout, one client per process (the default).
    Stdio,
    /// Streamable HTTP on a loopback address, bearer token required.
    Http {
        /// Address to listen on, already checked loopback.
        address: SocketAddr,
        /// Token every request must present.
        token: String,
    },
}

/// Serve the tool surface until the client closes the connection.
///
/// # Errors
///
/// [`Error::Transport`] when the runtime, the transport or the protocol
/// handshake fails, [`Error::BindRefused`] only from [`http_plan`].
pub fn serve(env: Env, gates: Gates, transport: Transport) -> Result<std::process::ExitCode> {
    let runtime = tokio::runtime::Builder::new_multi_thread()
        .enable_all()
        .build()
        .map_err(|error| Error::Transport(format!("cannot start the runtime: {error}")))?;
    match transport {
        Transport::Stdio => runtime.block_on(serve_stdio(env, gates))?,
        Transport::Http { address, token } => {
            runtime.block_on(serve_http(env, gates, address, token))?;
        }
    }
    Ok(std::process::ExitCode::SUCCESS)
}

/// Decide where `--http` may listen, before a socket exists.
///
/// The two refusals of decision D6 are checked here, so they hold for a server
/// that is started by a harness as much as for one a human typed: the address
/// must be a loopback one (no name resolution: a numeric IP and a port), and a
/// token must be available. A name such as `localhost` is refused on purpose —
/// resolving it is how a bind ends up somewhere nobody intended.
///
/// # Errors
///
/// [`Error::BindRefused`], with the reason in the message.
pub fn http_plan(address: &str, token: Option<&str>) -> Result<(SocketAddr, String)> {
    let parsed: SocketAddr = address.trim().parse().map_err(|_| Error::BindRefused {
        address: address.to_string(),
        reason: "not a numeric IP address and a port (use 127.0.0.1:PORT)",
    })?;
    if !parsed.ip().is_loopback() {
        return Err(Error::BindRefused {
            address: address.to_string(),
            reason: "not a loopback address",
        });
    }
    let token = token
        .map(str::trim)
        .filter(|token| !token.is_empty())
        .ok_or_else(|| Error::BindRefused {
            address: address.to_string(),
            reason: "no token (pass --token or set QP_MCP_HTTP_TOKEN)",
        })?;
    Ok((parsed, token.to_string()))
}

/// The stdio half of [`serve`].
async fn serve_stdio(env: Env, gates: Gates) -> Result<()> {
    let service = template(env, gates)
        .serve(rmcp::transport::stdio())
        .await
        .map_err(|error| Error::Transport(format!("the MCP handshake failed: {error}")))?;
    service
        .waiting()
        .await
        .map_err(|error| Error::Transport(format!("the MCP session failed: {error}")))?;
    Ok(())
}

/// The streamable-HTTP half of [`serve`].
///
/// The listener is bound after [`http_plan`] has approved the address, and the
/// token check is a layer in front of every route, so an unauthenticated
/// request never reaches the protocol service.
async fn serve_http(env: Env, gates: Gates, address: SocketAddr, token: String) -> Result<()> {
    let listener = tokio::net::TcpListener::bind(address)
        .await
        .map_err(|source| Error::Transport(format!("cannot bind {address}: {source}")))?;
    let bound = listener
        .local_addr()
        .map_err(|source| Error::Transport(format!("cannot read the bound address: {source}")))?;
    let template = template(env, gates);
    let service: StreamableHttpService<QpServer, LocalSessionManager> = StreamableHttpService::new(
        move || Ok(template.clone()),
        Default::default(),
        StreamableHttpServerConfig::default(),
    );
    let router = axum::Router::new()
        .route_service("/mcp", service)
        .layer(axum::middleware::from_fn(
            move |request, next: axum::middleware::Next| {
                let token = token.clone();
                async move {
                    if authorized(&request, &token) {
                        next.run(request).await
                    } else {
                        unauthorized()
                    }
                }
            },
        ));
    eprintln!(
        "qp_mcp: streamable HTTP on http://{bound}/mcp (loopback only, bearer token required)"
    );
    axum::serve(listener, router)
        .await
        .map_err(|source| Error::Transport(format!("the HTTP server failed: {source}")))
}

/// The handler a session runs: one environment, the gates, no state of its own.
fn template(env: Env, gates: Gates) -> QpServer {
    QpServer {
        env: Arc::new(env),
        gates,
    }
}

/// Whether a request presents the server's bearer token.
///
/// The comparison is length-first and byte-wise constant-time within a length:
/// the token is a shared secret, and a local attacker who can time a refusal
/// should not be able to walk it.
fn authorized(request: &axum::extract::Request, token: &str) -> bool {
    request
        .headers()
        .get(axum::http::header::AUTHORIZATION)
        .and_then(|value| value.to_str().ok())
        .and_then(|value| value.strip_prefix("Bearer "))
        .is_some_and(|given| constant_time_eq(given.as_bytes(), token.as_bytes()))
}

/// Byte-wise comparison whose running time depends on the lengths only.
fn constant_time_eq(left: &[u8], right: &[u8]) -> bool {
    if left.len() != right.len() {
        return false;
    }
    left.iter()
        .zip(right)
        .fold(0u8, |acc, (a, b)| acc | (a ^ b))
        == 0
}

/// The refusal a request without a token gets.
fn unauthorized() -> axum::response::Response {
    use axum::response::IntoResponse;

    (
        axum::http::StatusCode::UNAUTHORIZED,
        "qp_mcp: a bearer token is required (Authorization: Bearer <token>)\n",
    )
        .into_response()
}

/// The handler: one environment, the gates, no state of its own.
#[derive(Debug, Clone)]
struct QpServer {
    /// The tree being served.
    env: Arc<Env>,
    /// The gates the command line opened.
    gates: Gates,
}

impl ServerHandler for QpServer {
    fn get_info(&self) -> ServerConfig {
        ServerConfig::new(ServerCapabilities::builder().enable_tools().build())
            .with_server_info(Implementation::new("qp_mcp", VERSION))
            .with_instructions(tools::INSTRUCTIONS)
    }

    async fn list_tools(
        &self,
        _request: Option<PaginatedRequestParams>,
        _context: RequestContext<RoleServer>,
    ) -> std::result::Result<ListToolsResult, McpError> {
        let listed = tools::TOOLS.iter().map(mcp_tool).collect();
        Ok(ListToolsResult::with_all_items(listed))
    }

    async fn call_tool(
        &self,
        request: CallToolRequestParams,
        _context: RequestContext<RoleServer>,
    ) -> std::result::Result<CallToolResponse, McpError> {
        let name = request.name.to_string();
        let args = request
            .arguments
            .map_or_else(|| Value::Object(JsonObject::default()), Value::Object);
        let env = Arc::clone(&self.env);
        let gates = self.gates;
        let outcome =
            tokio::task::spawn_blocking(move || tools::dispatch(&env, gates, &name, &args)).await;
        let result = match outcome {
            Ok(Ok(value)) => success(value),
            Ok(Err(error)) => failure(&error),
            Err(error) => CallToolResult::structured_error(json!({
                "code": "internal_error",
                "message": format!("the tool task failed: {error}"),
            })),
        };
        Ok(CallToolResponse::Complete(result))
    }
}

/// One entry of `tools/list`, from the core table.
fn mcp_tool(tool: &'static tools::Tool) -> McpTool {
    let schema: JsonObject =
        serde_json::from_str(tool.schema).expect("the embedded schemas are JSON");
    McpTool::new(tool.name, tool.description, schema)
}

/// A successful answer: the JSON value, structured for clients that read it
/// and pretty-printed as text for the others.
fn success(value: Value) -> CallToolResult {
    let mut result = CallToolResult::structured(value);
    if let Some(content) = result.content.first_mut() {
        let text = serde_json::to_string_pretty(&result.structured_content)
            .unwrap_or_else(|_| "{}".to_string());
        *content = ContentBlock::text(text);
    }
    result
}

/// A tool-level failure: the machine code and the message, which is what
/// `qp_get`'s refusals have to say.
fn failure(error: &Error) -> CallToolResult {
    CallToolResult::structured_error(json!({
        "code": error.code(),
        "message": error.to_string(),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every schema of the table parses into the wire type, and the name is
    /// the one the table declares.
    #[test]
    fn tools_convert() {
        for tool in tools::TOOLS {
            let converted = mcp_tool(tool);
            assert_eq!(converted.name, tool.name);
            assert_eq!(converted.input_schema["type"], "object");
        }
    }

    /// A failure is readable: the code is the machine code, the message is the
    /// reference text.
    #[test]
    fn failures_carry_code_and_message() {
        let error = Error::EzfioMissing {
            path: std::path::PathBuf::from("/tmp/nope.ezfio"),
        };
        let result = failure(&error);
        assert_eq!(result.is_error, Some(true));
        let body = result.structured_content.expect("structured");
        assert_eq!(body["code"], "ezfio_missing");
        assert!(
            body["message"]
                .as_str()
                .expect("message")
                .contains("the EZFIO directory does not exist")
        );
    }

    /// A success is structured and the text mirror is the pretty form.
    #[test]
    fn successes_are_structured_and_pretty() {
        let result = success(json!({"value": 1}));
        assert_eq!(result.is_error, Some(false));
        match &result.content[0] {
            ContentBlock::Text(text) => assert_eq!(text.text, "{\n  \"value\": 1\n}"),
            other => panic!("unexpected content {other:?}"),
        }
    }

    /// A non-loopback bind is refused with its own code, whatever the token.
    #[test]
    fn non_loopback_binds_are_refused() {
        for address in ["0.0.0.0:8765", "[::]:8765", "192.168.1.10:8765", "10.0.0.1:1"] {
            let error = http_plan(address, Some("secret")).expect_err(address);
            assert_eq!(error.code(), "bind_refused", "{address}");
            assert!(
                error.to_string().contains("not a loopback address"),
                "{address}: {error}"
            );
        }
    }

    /// A loopback bind needs a token; a name is refused before any DNS runs.
    #[test]
    fn http_needs_a_token_and_a_numeric_address() {
        let (address, token) =
            http_plan("127.0.0.1:8765", Some("  secret  ")).expect("loopback");
        assert!(address.ip().is_loopback());
        assert_eq!(token, "secret", "the token is trimmed, not stored as typed");
        assert!(
            http_plan("[::1]:8765", Some("secret"))
                .expect("IPv6 loopback")
                .0
                .ip()
                .is_loopback()
        );

        let error = http_plan("127.0.0.1:8765", None).expect_err("no token");
        assert_eq!(error.code(), "bind_refused");
        assert!(error.to_string().contains("no token"), "{error}");
        let error = http_plan("127.0.0.1:8765", Some("   ")).expect_err("blank token");
        assert_eq!(error.code(), "bind_refused");

        let error = http_plan("localhost:8765", Some("secret")).expect_err("name");
        assert_eq!(error.code(), "bind_refused");
        assert!(error.to_string().contains("numeric IP"), "{error}");
        let error = http_plan("127.0.0.1", Some("secret")).expect_err("no port");
        assert_eq!(error.code(), "bind_refused");
    }

    /// The bearer token is compared exactly, and a prefix or a longer value is
    /// not a match.
    #[test]
    fn tokens_are_compared_exactly() {
        assert!(constant_time_eq(b"secret", b"secret"));
        assert!(!constant_time_eq(b"secret", b"secre"));
        assert!(!constant_time_eq(b"secret", b"secret2"));
        assert!(!constant_time_eq(b"", b"secret"));
        assert!(constant_time_eq(b"", b""));

        let request = axum::http::Request::builder()
            .header("authorization", "Bearer secret")
            .body(axum::body::Body::empty())
            .expect("request");
        assert!(authorized(&request, "secret"));
        assert!(!authorized(&request, "other"));

        let bare = axum::http::Request::builder()
            .body(axum::body::Body::empty())
            .expect("request");
        assert!(!authorized(&bare, "secret"));
    }
}
