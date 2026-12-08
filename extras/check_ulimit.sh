#!/bin/bash

# Script to check and optionally increase file descriptor limits
# This addresses the "Too many open files" error in BindCraft

echo "BindCraft File Descriptor Limit Checker"
echo "========================================"

# Check current limits
echo "Current file descriptor limits:"
echo "Soft limit: $(ulimit -n)"
echo "Hard limit: $(ulimit -Hn)"

# Check system-wide limits
if [ -f /proc/sys/fs/file-max ]; then
    echo "System-wide limit: $(cat /proc/sys/fs/file-max)"
fi

# Recommended minimum for BindCraft
RECOMMENDED_LIMIT=65536

current_soft=$(ulimit -n)
if [ "$current_soft" -lt "$RECOMMENDED_LIMIT" ]; then
    echo ""
    echo "WARNING: Current soft limit ($current_soft) is below recommended ($RECOMMENDED_LIMIT)"
    echo ""
    echo "To fix the 'Too many open files' error, you can:"
    echo ""
    echo "1. TEMPORARY FIX (current session only):"
    echo "   ulimit -Sn $RECOMMENDED_LIMIT"
    echo ""
    echo "2. PERMANENT FIX (add to ~/.bashrc or ~/.zshrc):"
    echo "   echo 'ulimit -Sn $RECOMMENDED_LIMIT' >> ~/.bashrc"
    echo "   source ~/.bashrc"
    echo ""
    echo "3. SYSTEM-WIDE FIX (requires root, add to /etc/security/limits.conf):"
    echo "   * soft nofile $RECOMMENDED_LIMIT"
    echo "   * hard nofile $RECOMMENDED_LIMIT"
    echo ""
    
    is_sourced=0
    if [[ -n "${BASH_VERSION:-}" ]]; then
        [[ "${BASH_SOURCE[0]}" != "$0" ]] && is_sourced=1
    elif [[ -n "${ZSH_VERSION:-}" ]]; then
        [[ "${ZSH_EVAL_CONTEXT:-}" == *:file* ]] && is_sourced=1
    fi

    if [[ "$is_sourced" -eq 1 ]]; then
        printf "Would you like to raise the soft limit in this shell now? (y/n): "
        read -r REPLY
        if [[ "$REPLY" =~ ^[Yy]$ ]]; then
            if ulimit -Sn "$RECOMMENDED_LIMIT"; then
                echo "File descriptor soft limit set to $(ulimit -Sn) (hard limit: $(ulimit -Hn)) for this shell session."
            else
                echo "ERROR: Could not raise soft limit to $RECOMMENDED_LIMIT (hard limit: $(ulimit -Hn))." >&2
                return 1
            fi
        fi
    else
        echo "Because this script is running in a subshell, it cannot modify your calling shell's limit."
        echo "Run 'ulimit -Sn $RECOMMENDED_LIMIT' (or 'source extras/check_ulimit.sh') in your terminal."
    fi
else
    echo ""
    echo "✓ File descriptor limit looks good for BindCraft!"
fi

echo ""
echo "Note: bindcraft.py automatically attempts to raise the soft open-file limit to $RECOMMENDED_LIMIT at startup."
